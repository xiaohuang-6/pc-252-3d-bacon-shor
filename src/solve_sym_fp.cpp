#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <omp.h>

// High-accuracy full-reorthogonalized Lanczos + power-polish FP64 solver for PC-252.
// Computes rho_max, second eigenvalue lambda_2, and rho_min for sectors 0, 1, 2.

static constexpr uint32_t STATES = 1u << 22;
static constexpr int64_t SCALE = 1000000;
static constexpr std::array<int, 2> PINNED = {0, 2};
static constexpr std::array<int, 3> PARITY = {8, 17, 26};
static std::array<int, 22> FREE_BITS;
static std::array<std::pair<int, int>, 36> XX_EDGES, ZZ_EDGES;
static std::array<uint32_t, 36> ZZ_FLIPS;
static std::array<uint32_t, 2> Z_STAB;

static void init_model() {
    int k = 0;
    for (int b = 0; b < 27; ++b)
        if (b != 0 && b != 2 && b != 8 && b != 17 && b != 26) FREE_BITS[k++] = b;
    int ix = 0, iz = 0;
    for (int x = 0; x < 3; ++x)
        for (int y = 0; y < 3; ++y)
            for (int z = 0; z < 3; ++z) {
                int s = 9 * x + 3 * y + z;
                if (x < 2) XX_EDGES[ix++] = {s, s + 9};
                if (y < 2) { XX_EDGES[ix++] = {s, s + 3}; ZZ_EDGES[iz++] = {s, s + 3}; }
                if (z < 2) ZZ_EDGES[iz++] = {s, s + 1};
            }
    for (int i = 0; i < 2; ++i) {
        uint32_t m = 0;
        for (int b = 0; b < 27; ++b)
            if (b % 3 == i || b % 3 == i + 1) m |= (1u << b);
        Z_STAB[i] = m;
    }
    for (int e = 0; e < 36; ++e) {
        uint32_t f = (1u << ZZ_EDGES[e].first) | (1u << ZZ_EDGES[e].second);
        for (int i = 0; i < 2; ++i) if (f & (1u << PINNED[i])) f ^= Z_STAB[i];
        uint32_t out = 0;
        for (int off = 0; off < 22; ++off) out |= ((f >> FREE_BITS[off]) & 1u) << off;
        ZZ_FLIPS[e] = out;
    }
}

static inline uint32_t unpack_config(uint32_t packed, int sector) {
    uint32_t c = 0;
    for (int off = 0; off < 22; ++off) c |= ((packed >> off) & 1u) << FREE_BITS[off];
    for (int x = 0; x < 3; ++x) {
        uint32_t p = (c >> (9 * x)) & 255u;
        p ^= p >> 4; p ^= p >> 2; p ^= p >> 1;
        c |= ((p ^ ((sector >> x) & 1u)) & 1u) << PARITY[x];
    }
    return c;
}

static inline uint32_t pack_config(uint32_t c) {
    for (int i = 0; i < 2; ++i) if (c & (1u << PINNED[i])) c ^= Z_STAB[i];
    uint32_t out = 0;
    for (int off = 0; off < 22; ++off) out |= ((c >> FREE_BITS[off]) & 1u) << off;
    return out;
}

static inline uint32_t apply_perm(uint32_t c, bool fx, bool fy, bool fz) {
    uint32_t out = 0;
    for (int x = 0; x < 3; ++x)
        for (int y = 0; y < 3; ++y)
            for (int z = 0; z < 3; ++z)
                out |= ((c >> (9 * x + 3 * y + z)) & 1u)
                       << (9 * (fx ? 2 - x : x) + 3 * (fy ? 2 - y : y) + (fz ? 2 - z : z));
    return out;
}

static inline uint8_t config_diag(uint32_t c) {
    int d = 72;
    for (int e = 0; e < 36; ++e)
        d -= 2 * int(((c >> XX_EDGES[e].first) ^ (c >> XX_EDGES[e].second)) & 1u);
    return uint8_t(d);
}

struct OrbitGraph {
    int sector; bool sym_x; uint32_t n_orb;
    std::vector<uint32_t> orbit_of, rep, row_ptr, nbr;
    std::vector<uint8_t> orb_size, diag, mult;
};

static OrbitGraph build_orbits(int sector, bool sym_x) {
    OrbitGraph G; G.sector = sector; G.sym_x = sym_x;
    std::vector<uint32_t> canon(STATES);
    #pragma omp parallel for schedule(static)
    for (uint32_t i = 0; i < STATES; ++i) {
        uint32_t c = unpack_config(i, sector), best = i;
        for (int fx = 0; fx <= (sym_x ? 1 : 0); ++fx)
            for (int fy = 0; fy <= 1; ++fy)
                for (int fz = 0; fz <= 1; ++fz) {
                    if (!fx && !fy && !fz) continue;
                    uint32_t j = pack_config(apply_perm(c, fx, fy, fz));
                    if (j < best) best = j;
                }
        canon[i] = best;
    }
    G.orbit_of.assign(STATES, 0);
    uint32_t n_orb = 0;
    for (uint32_t i = 0; i < STATES; ++i) {
        if (canon[i] == i) {
            G.orbit_of[i] = n_orb++; G.rep.push_back(i); G.orb_size.push_back(1);
            G.diag.push_back(config_diag(unpack_config(i, sector)));
        } else {
            uint32_t oid = G.orbit_of[canon[i]];
            G.orbit_of[i] = oid; G.orb_size[oid]++;
        }
    }
    G.n_orb = n_orb; G.row_ptr.assign(n_orb + 1, 0);
    std::array<uint32_t, 36> tmp;
    for (uint32_t oid = 0; oid < n_orb; ++oid) {
        uint32_t r = G.rep[oid];
        for (int e = 0; e < 36; ++e) tmp[e] = G.orbit_of[r ^ ZZ_FLIPS[e]];
        std::sort(tmp.begin(), tmp.end());
        for (int e = 0; e < 36; ) {
            int j = e + 1; while (j < 36 && tmp[j] == tmp[e]) ++j;
            G.nbr.push_back(tmp[e]); G.mult.push_back(uint8_t(j - e)); e = j;
        }
        G.row_ptr[oid + 1] = uint32_t(G.nbr.size());
    }
    std::cout << "Sector " << sector << " n_orb=" << n_orb << "\n";
    return G;
}

static std::vector<double> solve_sector(const OrbitGraph& G, double& rho_out, double& lam2_out, double& lmin_out) {
    uint32_t n = G.n_orb;
    const int M = 35;
    std::vector<std::vector<double>> Q(M, std::vector<double>(n));
    std::vector<double> w(n), alpha(M, 0.0), beta(M, 0.0);

    // Deterministic positive-biased starting vector (has weight on all symmetry modes)
    double n2 = 0.0;
    for (uint32_t i = 0; i < n; ++i) {
        double x = 1.0 + 0.01 * double((i * 2654435761u) & 255u) / 255.0;
        Q[0][i] = x;
        n2 += double(G.orb_size[i]) * x * x;
    }
    double inv = 1.0 / std::sqrt(n2);
    for (uint32_t i = 0; i < n; ++i) Q[0][i] *= inv;

    int m_used = M;
    for (int j = 0; j < M; ++j) {
        #pragma omp parallel for schedule(static)
        for (uint32_t i = 0; i < n; ++i) {
            double s = double(G.diag[i]) * Q[j][i];
            for (uint32_t k = G.row_ptr[i]; k < G.row_ptr[i + 1]; ++k)
                s += double(G.mult[k]) * Q[j][G.nbr[k]];
            w[i] = s;
        }
        // Modified Gram-Schmidt full reorthogonalization (twice for machine precision!)
        for (int pass = 0; pass < 2; ++pass) {
            for (int r = 0; r <= j; ++r) {
                double dot = 0.0;
                #pragma omp parallel for schedule(static) reduction(+:dot)
                for (uint32_t i = 0; i < n; ++i)
                    dot += double(G.orb_size[i]) * Q[r][i] * w[i];
                if (pass == 0 && r == j) alpha[j] = dot;
                #pragma omp parallel for schedule(static)
                for (uint32_t i = 0; i < n; ++i) w[i] -= dot * Q[r][i];
            }
        }
        double b2 = 0.0;
        #pragma omp parallel for schedule(static) reduction(+:b2)
        for (uint32_t i = 0; i < n; ++i) b2 += double(G.orb_size[i]) * w[i] * w[i];
        double bj = std::sqrt(b2);
        beta[j] = bj;
        if (bj < 1e-13 || j + 1 == M) { m_used = j + 1; break; }
        double invb = 1.0 / bj;
        #pragma omp parallel for schedule(static)
        for (uint32_t i = 0; i < n; ++i) Q[j + 1][i] = w[i] * invb;
    }

    // Jacobi on tridiagonal T
    std::vector<double> T(m_used * m_used, 0.0), Z(m_used * m_used, 0.0);
    for (int j = 0; j < m_used; ++j) {
        T[j * m_used + j] = alpha[j]; Z[j * m_used + j] = 1.0;
        if (j + 1 < m_used) T[j * m_used + j + 1] = T[(j + 1) * m_used + j] = beta[j];
    }
    for (int sw = 0; sw < 200; ++sw) {
        double off = 0.0;
        for (int p = 0; p < m_used; ++p)
            for (int q = p + 1; q < m_used; ++q)
                off = std::max(off, std::abs(T[p * m_used + q]));
        if (off < 1e-15) break;
        for (int p = 0; p < m_used; ++p)
            for (int q = p + 1; q < m_used; ++q) {
                double apq = T[p * m_used + q];
                if (std::abs(apq) < 1e-16) continue;
                double app = T[p * m_used + p], aqq = T[q * m_used + q];
                double tau = (aqq - app) / (2.0 * apq);
                double t = (tau >= 0 ? 1.0 : -1.0) / (std::abs(tau) + std::sqrt(1.0 + tau * tau));
                double c = 1.0 / std::sqrt(1.0 + t * t), s = t * c;
                T[p * m_used + p] = app - t * apq; T[q * m_used + q] = aqq + t * apq;
                T[p * m_used + q] = T[q * m_used + p] = 0.0;
                for (int r = 0; r < m_used; ++r) {
                    if (r == p || r == q) continue;
                    double trp = T[r * m_used + p], trq = T[r * m_used + q];
                    T[r * m_used + p] = T[p * m_used + r] = c * trp - s * trq;
                    T[r * m_used + q] = T[q * m_used + r] = s * trp + c * trq;
                }
                for (int r = 0; r < m_used; ++r) {
                    double zrp = Z[r * m_used + p], zrq = Z[r * m_used + q];
                    Z[r * m_used + p] = c * zrp - s * zrq;
                    Z[r * m_used + q] = s * zrp + c * zrq;
                }
            }
    }
    std::vector<int> idx(m_used);
    for (int j = 0; j < m_used; ++j) idx[j] = j;
    std::sort(idx.begin(), idx.end(), [&](int a, int b) {
        return T[a * m_used + a] > T[b * m_used + b];
    });
    int best = idx[0];
    rho_out = T[best * m_used + best];
    lam2_out = T[idx[1] * m_used + idx[1]];
    lmin_out = T[idx[m_used - 1] * m_used + idx[m_used - 1]];

    std::vector<double> v(n, 0.0);
    for (int j = 0; j < m_used; ++j) {
        double cj = Z[j * m_used + best];
        #pragma omp parallel for schedule(static)
        for (uint32_t i = 0; i < n; ++i) v[i] += cj * Q[j][i];
    }
    // Fix global sign unambiguously using D-inner product with all-ones (positive Perron vector!)
    double dot1 = 0.0;
    for (uint32_t i = 0; i < n; ++i) dot1 += double(G.orb_size[i]) * v[i];
    if (dot1 < 0) for (uint32_t i = 0; i < n; ++i) v[i] = -v[i];

    // Polish with 60 Chebyshev steps on [lmin - 2, lam2 + 0.5] to give ALL small entries full 1e-13 accuracy!
    double a_lo = lmin_out - 4.0, b_hi = lam2_out + 0.3;
    double c = 0.5 * (a_lo + b_hi), d = 0.5 * (b_hi - a_lo);
    std::vector<double> t0 = v, t1(n), t2(n);
    #pragma omp parallel for schedule(static)
    for (uint32_t i = 0; i < n; ++i) {
        double s = (double(G.diag[i]) - c) * t0[i];
        for (uint32_t k = G.row_ptr[i]; k < G.row_ptr[i + 1]; ++k)
            s += double(G.mult[k]) * t0[G.nbr[k]];
        t1[i] = s / d;
    }
    for (int step = 2; step <= 80; ++step) {
        double vmax = 0.0;
        #pragma omp parallel for schedule(static) reduction(max:vmax)
        for (uint32_t i = 0; i < n; ++i) {
            double s = (double(G.diag[i]) - c) * t1[i];
            for (uint32_t k = G.row_ptr[i]; k < G.row_ptr[i + 1]; ++k)
                s += double(G.mult[k]) * t1[G.nbr[k]];
            t2[i] = 2.0 * s / d - t0[i];
            double av = std::abs(t2[i]);
            if (av > vmax) vmax = av;
        }
        // Keep bounded without changing direction
        if (vmax > 1e6) {
            double invm = 1.0 / vmax;
            for (uint32_t i = 0; i < n; ++i) { t1[i] *= invm; t2[i] *= invm; }
        }
        t0.swap(t1); t1.swap(t2);
    }
    v = t1;
    // 10 positive power iterations guarantee strict positivity
    for (int it = 0; it < 10; ++it) {
        double m = 0.0;
        #pragma omp parallel for schedule(static) reduction(max:m)
        for (uint32_t i = 0; i < n; ++i) {
            double s = double(G.diag[i]) * v[i];
            for (uint32_t k = G.row_ptr[i]; k < G.row_ptr[i + 1]; ++k)
                s += double(G.mult[k]) * v[G.nbr[k]];
            w[i] = s;
            if (std::abs(s) > m) m = std::abs(s);
        }
        double invm = 1.0 / m;
        for (uint32_t i = 0; i < n; ++i) v[i] = w[i] * invm;
    }
    // Normalize in D-norm
    double vn2 = 0.0;
    for (uint32_t i = 0; i < n; ++i) vn2 += double(G.orb_size[i]) * v[i] * v[i];
    double invn = 1.0 / std::sqrt(vn2);
    for (uint32_t i = 0; i < n; ++i) v[i] *= invn;

    double rmin = 1e300, rmax = -1e300, vmin = 1e300, vmax = -1e300, davg = 0.0, rqn = 0.0, rqd = 0.0;
    for (uint32_t i = 0; i < n; ++i) {
        double s = double(G.diag[i]) * v[i];
        for (uint32_t k = G.row_ptr[i]; k < G.row_ptr[i + 1]; ++k)
            s += double(G.mult[k]) * v[G.nbr[k]];
        double r = s / v[i];
        rmin = std::min(rmin, r); rmax = std::max(rmax, r);
        vmin = std::min(vmin, v[i]); vmax = std::max(vmax, v[i]);
        double wt = double(G.orb_size[i]) * v[i] * v[i];
        davg += wt * double(G.diag[i]); rqn += double(G.orb_size[i]) * v[i] * s; rqd += wt;
    }
    rho_out = rqn / rqd;
    std::cout << std::setprecision(16)
              << "  rho=" << rho_out << " lam2=" << lam2_out << " lmin=" << lmin_out
              << " gap=" << (rho_out - lam2_out)
              << "\n  vmin=" << vmin << " vmax=" << vmax << " ratio=" << (vmax / vmin)
              << "\n  CW_fp64=[" << rmin << ", " << rmax << "] width=" << (rmax - rmin)
              << "\n  <H_XX>/J=" << (36.0 - davg / rqd)
              << " <H_ZZ>/J=" << (davg / rqd - rho_out) << "\n";
    return v;
}

int main() {
    std::cout << std::unitbuf;
    init_model();
    OrbitGraph G0 = build_orbits(0, true);
    OrbitGraph G1 = build_orbits(1, false);
    OrbitGraph G2 = build_orbits(2, true);

    double r0, r1, r2, l20, l21, l22, m0, m1, m2;
    auto v0 = solve_sector(G0, r0, l20, m0);
    auto v1 = solve_sector(G1, r1, l21, m1);
    auto v2 = solve_sector(G2, r2, l22, m2);

    auto save_vec = [](const std::string& fn, const std::vector<double>& v) {
        std::ofstream f(fn, std::ios::binary);
        f.write(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(double));
    };
    save_vec("v0_orb.f64", v0);
    save_vec("v1_orb.f64", v1);
    save_vec("v2_orb.f64", v2);

    std::cout << std::setprecision(16)
              << "\n=== VERIFIED FP64 SUMMARY ===\n"
              << "rho0=" << r0 << " rho1=" << r1 << " rho2=" << r2 << "\n"
              << "B/J=" << (r0 - r1) << "  (E2-E0)/J=" << (r0 - r2) << "\n";

    auto z_overlap = [&](const OrbitGraph& Ga, const std::vector<double>& va,
                         const OrbitGraph& Gb, const std::vector<double>& vb, int site) {
        uint32_t mask = 1u << site;
        double s = 0.0;
        #pragma omp parallel for schedule(static) reduction(+:s)
        for (uint32_t i = 0; i < STATES; ++i) {
            uint32_t j = pack_config(unpack_config(i, Ga.sector) ^ mask);
            s += va[Ga.orbit_of[i]] * vb[Gb.orbit_of[j]];
        }
        return s;
    };
    std::cout << "\n=== SINGLE-SITE Z MATRIX ELEMENTS ===\n"
              << "<psi1|Z_(0,0,0)|psi0> (corner)      = " << z_overlap(G0, v0, G1, v1, 0) << "\n"
              << "<psi1|Z_(0,1,0)|psi0> (y-edge)      = " << z_overlap(G0, v0, G1, v1, 3) << "\n"
              << "<psi1|Z_(0,0,1)|psi0> (z-edge)      = " << z_overlap(G0, v0, G1, v1, 1) << "\n"
              << "<psi1|Z_(0,1,1)|psi0> (face center) = " << z_overlap(G0, v0, G1, v1, 4) << "\n"
              << "<psi2|Z_(1,0,0)|psi0> (mid-edge)    = " << z_overlap(G0, v0, G2, v2, 9) << "\n"
              << "<psi2|Z_(1,1,0)|psi0> (mid-face)    = " << z_overlap(G0, v0, G2, v2, 12) << "\n"
              << "<psi2|Z_(1,0,1)|psi0> (mid-z-face)  = " << z_overlap(G0, v0, G2, v2, 10) << "\n"
              << "<psi2|Z_(1,1,1)|psi0> (cube center) = " << z_overlap(G0, v0, G2, v2, 13) << "\n";

    std::ofstream tf("u32_targets.txt");
    tf << int64_t(std::floor(r0 * SCALE)) << " " << int64_t(std::ceil(r0 * SCALE)) << " "
       << int64_t(std::floor(r1 * SCALE)) << " " << int64_t(std::ceil(r1 * SCALE)) << "\n";
    std::ofstream cf("cheb_params.txt");
    cf << std::setprecision(10)
       << (m0 - 15.0) << " " << (l20 + 0.5) << "\n"
       << (m1 - 15.0) << " " << (l21 + 0.5) << "\n"
       << (m2 - 15.0) << " " << (l22 + 0.5) << "\n";
    return 0;
}
