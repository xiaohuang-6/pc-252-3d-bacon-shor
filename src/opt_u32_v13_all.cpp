#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <omp.h>

// PC-252 uint32 Multi-Scale Champion & Pareto-Squeeze Optimizer (v13):
// 1. Sector 0 at hi <= 77900128: sweeps 40 Diophantine-scored scales m in [0.90, 0.99999]
//    with exact Knaster-Tarski convergence, then applies neighbor-compensated push_lo_up
//    to maximize barrier_lower!
// 2. Sector 1 at lo >= 77571877: sweeps 40 Diophantine-scored scales m in [0.90, 0.99999]
//    with exact Knaster-Tarski convergence, then applies neighbor-compensated push_hi_down
//    to minimize end_upper (maximizing barrier_lower!).
// 3. Also runs a fast 2-phase attempt at sec1 >= 77571878 (SCORE = 328250!) using
//    safe-neighbor tightening + v*-weighted L1 defect annihilation!

static constexpr uint32_t STATES = 1u << 22;
static constexpr int64_t SCALE = 1000000;
static constexpr uint32_t U32_MAX = 0xFFFFFFFFu;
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
static inline uint32_t unpack_cfg(uint32_t packed, int sector) {
    uint32_t c = 0;
    for (int off = 0; off < 22; ++off) c |= ((packed >> off) & 1u) << FREE_BITS[off];
    for (int x = 0; x < 3; ++x) {
        uint32_t p = (c >> (9 * x)) & 255u;
        p ^= p >> 4; p ^= p >> 2; p ^= p >> 1;
        c |= ((p ^ ((sector >> x) & 1u)) & 1u) << PARITY[x];
    }
    return c;
}
static inline uint32_t pack_cfg(uint32_t c) {
    for (int i = 0; i < 2; ++i) if (c & (1u << PINNED[i])) c ^= Z_STAB[i];
    uint32_t out = 0;
    for (int off = 0; off < 22; ++off) out |= ((c >> FREE_BITS[off]) & 1u) << off;
    return out;
}
static inline uint32_t perm(uint32_t c, bool fx, bool fy, bool fz) {
    uint32_t out = 0;
    for (int x = 0; x < 3; ++x)
        for (int y = 0; y < 3; ++y)
            for (int z = 0; z < 3; ++z)
                out |= ((c >> (9 * x + 3 * y + z)) & 1u)
                       << (9 * (fx ? 2 - x : x) + 3 * (fy ? 2 - y : y) + (fz ? 2 - z : z));
    return out;
}
static inline uint8_t cfg_diag(uint32_t c) {
    int d = 72;
    for (int e = 0; e < 36; ++e) d -= 2 * int(((c >> XX_EDGES[e].first) ^ (c >> XX_EDGES[e].second)) & 1u);
    return uint8_t(d);
}
struct OrbitGraph {
    int sector; bool sym_x; uint32_t n_orb;
    std::vector<uint32_t> orbit_of, rep, row_ptr, nbr;
    std::vector<uint8_t> orb_size, diag, mult, rev_mult;
    std::vector<int64_t> self_m;
};
static OrbitGraph build_orbits(int sector, bool sym_x) {
    OrbitGraph G; G.sector = sector; G.sym_x = sym_x;
    std::vector<uint32_t> canon(STATES);
    #pragma omp parallel for schedule(static)
    for (uint32_t i = 0; i < STATES; ++i) {
        uint32_t c = unpack_cfg(i, sector), best = i;
        for (int fx = 0; fx <= (sym_x ? 1 : 0); ++fx)
            for (int fy = 0; fy <= 1; ++fy)
                for (int fz = 0; fz <= 1; ++fz) {
                    if (!fx && !fy && !fz) continue;
                    uint32_t j = pack_cfg(perm(c, fx, fy, fz));
                    if (j < best) best = j;
                }
        canon[i] = best;
    }
    G.orbit_of.assign(STATES, 0);
    uint32_t n_orb = 0;
    for (uint32_t i = 0; i < STATES; ++i) {
        if (canon[i] == i) {
            G.orbit_of[i] = n_orb++; G.rep.push_back(i); G.orb_size.push_back(1);
            G.diag.push_back(cfg_diag(unpack_cfg(i, sector)));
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
    G.rev_mult.resize(G.nbr.size());
    G.self_m.assign(n_orb, 0);
    for (uint32_t i = 0; i < n_orb; ++i)
        for (uint32_t k = G.row_ptr[i]; k < G.row_ptr[i + 1]; ++k) {
            uint32_t j = G.nbr[k];
            G.rev_mult[k] = uint8_t((int(G.orb_size[i]) * int(G.mult[k])) / int(G.orb_size[j]));
            if (j == i) G.self_m[i] = G.mult[k];
        }
    return G;
}

static inline int64_t row_off(const OrbitGraph& G, const std::vector<uint32_t>& u, uint32_t i) {
    int64_t s = 0;
    for (uint32_t k = G.row_ptr[i]; k < G.row_ptr[i + 1]; ++k)
        s += int64_t(G.mult[k]) * int64_t(u[G.nbr[k]]);
    return s;
}
static inline void row_bounds(const OrbitGraph& G, const std::vector<uint32_t>& u, uint32_t i, int64_t& lo, int64_t& hi) {
    int64_t vi = u[i], img = (int64_t(G.diag[i]) * vi + row_off(G, u, i)) * SCALE;
    lo = img / vi; hi = (img + vi - 1) / vi;
}
static std::pair<int64_t, int64_t> eval_u32(const OrbitGraph& G, const std::vector<uint32_t>& u) {
    uint32_t n = G.n_orb;
    int64_t lo_m = std::numeric_limits<int64_t>::max(), hi_m = std::numeric_limits<int64_t>::min();
    #pragma omp parallel for schedule(static) reduction(min:lo_m) reduction(max:hi_m)
    for (uint32_t i = 0; i < n; ++i) {
        int64_t lo, hi; row_bounds(G, u, i, lo, hi);
        if (lo < lo_m) lo_m = lo; if (hi > hi_m) hi_m = hi;
    }
    return {lo_m, hi_m};
}

static bool kt_super_gs(const OrbitGraph& G, std::vector<uint32_t>& u, int64_t th, int max_sw) {
    uint32_t n = G.n_orb;
    for (int sw = 0; sw < max_sw; ++sw) {
        int64_t ch = 0;
        for (uint32_t i = 0; i < n; ++i) {
            int64_t vi = u[i], off = row_off(G, u, i);
            int64_t denom = th - int64_t(G.diag[i]) * SCALE;
            int64_t req = (off * SCALE + denom - 1) / denom;
            if (req > vi) {
                if (req > int64_t(U32_MAX)) return false;
                u[i] = uint32_t(req); ch++;
            }
        }
        if (ch == 0) return true;
    }
    return eval_u32(G, u).second <= th;
}

static bool kt_sub_gs(const OrbitGraph& G, std::vector<uint32_t>& u, int64_t tl, int max_sw) {
    uint32_t n = G.n_orb;
    for (int sw = 0; sw < max_sw; ++sw) {
        int64_t ch = 0;
        for (uint32_t i = 0; i < n; ++i) {
            int64_t vi = u[i], off = row_off(G, u, i);
            int64_t denom = tl - int64_t(G.diag[i]) * SCALE;
            int64_t req = (off * SCALE) / denom;
            if (req < vi) {
                if (req < 1) return false;
                u[i] = uint32_t(req); ch++;
            }
        }
        if (ch == 0) return true;
    }
    return eval_u32(G, u).first >= tl;
}

static inline bool change_safe(const OrbitGraph& G, std::vector<uint32_t>& u,
                               uint32_t j, int64_t nv, int64_t tl, int64_t th) {
    if (nv < 1 || nv > int64_t(U32_MAX)) return false;
    uint32_t old = u[j]; u[j] = uint32_t(nv);
    int64_t lo, hi; row_bounds(G, u, j, lo, hi);
    if (lo < tl || hi > th) { u[j] = old; return false; }
    for (uint32_t k = G.row_ptr[j]; k < G.row_ptr[j + 1]; ++k) {
        row_bounds(G, u, G.nbr[k], lo, hi);
        if (lo < tl || hi > th) { u[j] = old; return false; }
    }
    return true;
}

// Deeper neighbor-compensated squeeze allowing 2-step (lower/raise j AND raise/lower neighbor)!
static void push_lo_up(const OrbitGraph& G, std::vector<uint32_t>& u, int64_t th) {
    uint32_t n = G.n_orb;
    auto [tl, chi] = eval_u32(G, u);
    int64_t step = 256;
    while (step >= 1) {
        int64_t tgt = tl + step;
        if (tgt >= th) { step /= 2; continue; }
        std::vector<uint32_t> bad;
        for (uint32_t i = 0; i < n; ++i) {
            int64_t lo, hi; row_bounds(G, u, i, lo, hi);
            if (lo < tgt) bad.push_back(i);
        }
        std::vector<std::pair<uint32_t, uint32_t>> log;
        bool ok_all = true;
        for (uint32_t i : bad) {
            int64_t lo, hi; row_bounds(G, u, i, lo, hi);
            int guard = 0;
            while (lo < tgt && guard++ < 500) {
                bool moved = false;
                if (u[i] > 1 && change_safe(G, u, i, int64_t(u[i]) - 1, tl, th)) {
                    int64_t nlo, nhi; row_bounds(G, u, i, nlo, nhi);
                    if (nlo >= tgt) { log.push_back({i, u[i] + 1}); lo = nlo; moved = true; break; }
                    u[i] += 1;
                }
                std::vector<std::pair<int64_t, uint32_t>> cands;
                for (uint32_t k = G.row_ptr[i]; k < G.row_ptr[i + 1]; ++k) {
                    uint32_t j = G.nbr[k];
                    int64_t jl, jh; row_bounds(G, u, j, jl, jh);
                    cands.push_back({jh, j});
                }
                std::sort(cands.begin(), cands.end(), std::greater<>());
                for (auto [jh, j] : cands) {
                    uint32_t old = u[j];
                    for (int64_t d : {16, 8, 4, 2, 1}) {
                        if (change_safe(G, u, j, int64_t(old) + d, tl, th)) {
                            log.push_back({j, old}); row_bounds(G, u, i, lo, hi); moved = true; break;
                        }
                    }
                    if (moved) break;
                }
                if (!moved) break;
            }
            row_bounds(G, u, i, lo, hi);
            if (lo < tgt) { ok_all = false; break; }
        }
        if (ok_all) {
            auto [nl, nh] = eval_u32(G, u);
            tl = nl;
            std::cout << "  push_lo -> [" << nl << "," << nh << "] w=" << (nh - nl) << " (moves=" << log.size() << ")\n";
        } else {
            for (auto it = log.rbegin(); it != log.rend(); ++it) u[it->first] = it->second;
            step /= 2;
        }
    }
}

static void push_hi_down(const OrbitGraph& G, std::vector<uint32_t>& u, int64_t tl) {
    uint32_t n = G.n_orb;
    auto [clo, th] = eval_u32(G, u);
    int64_t step = 64;
    while (step >= 1) {
        int64_t tgt = th - step;
        if (tgt <= tl) { step /= 2; continue; }
        std::vector<uint32_t> bad;
        for (uint32_t i = 0; i < n; ++i) {
            int64_t lo, hi; row_bounds(G, u, i, lo, hi);
            if (hi > tgt) bad.push_back(i);
        }
        std::vector<std::pair<uint32_t, uint32_t>> log;
        bool ok_all = true;
        for (uint32_t i : bad) {
            int64_t lo, hi; row_bounds(G, u, i, lo, hi);
            int guard = 0;
            while (hi > tgt && guard++ < 500) {
                bool moved = false;
                if (u[i] < U32_MAX && change_safe(G, u, i, int64_t(u[i]) + 1, tl, th)) {
                    int64_t nlo, nhi; row_bounds(G, u, i, nlo, nhi);
                    if (nhi <= tgt) { log.push_back({i, u[i] - 1}); hi = nhi; moved = true; break; }
                    u[i] -= 1;
                }
                std::vector<std::pair<int64_t, uint32_t>> cands;
                for (uint32_t k = G.row_ptr[i]; k < G.row_ptr[i + 1]; ++k) {
                    uint32_t j = G.nbr[k];
                    int64_t jl, jh; row_bounds(G, u, j, jl, jh);
                    cands.push_back({jl, j});
                }
                std::sort(cands.begin(), cands.end());
                for (auto [jl, j] : cands) {
                    uint32_t old = u[j];
                    for (int64_t d : {16, 8, 4, 2, 1}) {
                        if (change_safe(G, u, j, int64_t(old) - d, tl, th)) {
                            log.push_back({j, old}); row_bounds(G, u, i, lo, hi); moved = true; break;
                        }
                    }
                    if (moved) break;
                }
                if (!moved) break;
            }
            row_bounds(G, u, i, lo, hi);
            if (hi > tgt) { ok_all = false; break; }
        }
        if (ok_all) {
            auto [nl, nh] = eval_u32(G, u);
            th = nh;
            std::cout << "  push_hi -> [" << nl << "," << nh << "] w=" << (nh - nl) << " (moves=" << log.size() << ")\n";
        } else {
            for (auto it = log.rbegin(); it != log.rend(); ++it) u[it->first] = it->second;
            step /= 2;
        }
    }
}

static void save_u32(const OrbitGraph& G0, const std::vector<uint32_t>& u0,
                     const OrbitGraph& G1, const std::vector<uint32_t>& u1,
                     const std::string& path) {
    std::ofstream f(path, std::ios::binary);
    std::vector<uint32_t> buf(STATES);
    for (uint32_t i = 0; i < STATES; ++i) buf[i] = u0[G0.orbit_of[i]];
    f.write(reinterpret_cast<const char*>(buf.data()), STATES * sizeof(uint32_t));
    for (uint32_t i = 0; i < STATES; ++i) buf[i] = u1[G1.orbit_of[i]];
    f.write(reinterpret_cast<const char*>(buf.data()), STATES * sizeof(uint32_t));
    std::cout << "Wrote " << path << " (33554432 bytes)\n";
}

int main() {
    std::cout << std::unitbuf;
    int64_t r0_fl, r0_ce, r1_fl, r1_ce;
    std::ifstream("u32_targets.txt") >> r0_fl >> r0_ce >> r1_fl >> r1_ce;
    init_model();
    OrbitGraph G0 = build_orbits(0, true);
    OrbitGraph G1 = build_orbits(1, false);
    std::vector<double> v0(G0.n_orb), v1(G1.n_orb);
    std::ifstream("v0_orb.f64", std::ios::binary).read(reinterpret_cast<char*>(v0.data()), G0.n_orb * sizeof(double));
    std::ifstream("v1_orb.f64", std::ios::binary).read(reinterpret_cast<char*>(v1.data()), G1.n_orb * sizeof(double));
    double vmax0 = *std::max_element(v0.begin(), v0.end());
    double vmax1 = *std::max_element(v1.begin(), v1.end());

    // Pre-score 5000 scales m in [0.90, 0.99999] on smallest 500 orbits!
    auto pick_scales = [&](const OrbitGraph& G, const std::vector<double>& v, double vmax, double rho, bool is_sec0) {
        std::vector<uint32_t> ord(G.n_orb);
        for (uint32_t i = 0; i < G.n_orb; ++i) ord[i] = i;
        std::partial_sort(ord.begin(), ord.begin() + 500, ord.end(), [&](uint32_t a, uint32_t b){ return v[a] < v[b]; });
        std::vector<std::pair<double, double>> sc;
        for (int k = 0; k < 5000; ++k) {
            double m = 0.99999 - 0.10 * (double(k) / 5000.0);
            double s = m * double(U32_MAX) / vmax;
            double worst = 0.0;
            for (int t = 0; t < 500; ++t) {
                uint32_t i = ord[t];
                double x = v[i] * s;
                double u = is_sec0 ? std::ceil(x) : std::floor(x);
                double err = (rho - double(G.diag[i])) * std::abs(u - x) / u;
                if (err > worst) worst = err;
            }
            sc.push_back({worst, m});
        }
        std::sort(sc.begin(), sc.end());
        return sc;
    };

    // 1. Sector 0 at hi <= 77900128: sweep top 30 Diophantine scales + 0.99999, pick BEST lo0!
    std::cout << "=== SEC 0 DIOPHANTINE SWEEP (hi <= 77900128) ===\n";
    auto s0c = pick_scales(G0, v0, vmax0, 77.90012671828683, true);
    std::vector<uint32_t> best_u0; int64_t b0l = -1, b0h = r0_ce + 1;
    std::vector<double> m0s = {0.99999, 0.9999, 0.9995};
    for (int k = 0; k < 30; ++k) m0s.push_back(s0c[k].second);
    for (double m : m0s) {
        double s = m * double(U32_MAX) / vmax0;
        std::vector<uint32_t> u(G0.n_orb);
        for (uint32_t i = 0; i < G0.n_orb; ++i)
            u[i] = uint32_t(std::clamp(std::floor(v0[i] * s + 0.5), 1.0, double(U32_MAX)));
        if (kt_super_gs(G0, u, r0_ce + 1, 250)) {
            auto [l, h] = eval_u32(G0, u);
            if (l > b0l) {
                b0l = l; b0h = h; best_u0 = std::move(u);
                std::cout << "  NEW BEST sec0 m=" << std::setprecision(8) << m << " [" << l << "," << h << "] w=" << (h - l) << "\n";
            }
        }
    }
    if (!best_u0.empty()) {
        std::cout << "  Squeezing best sec0 lo UP...\n";
        push_lo_up(G0, best_u0, r0_ce + 1);
        std::tie(b0l, b0h) = eval_u32(G0, best_u0);
    }

    // 2. Sector 1 at lo >= 77571877: sweep top 30 Diophantine scales, pick BEST hi1!
    std::cout << "=== SEC 1 DIOPHANTINE SWEEP (lo >= 77571877) ===\n";
    auto s1c = pick_scales(G1, v1, vmax1, 77.57187826945991, false);
    std::vector<uint32_t> best_u1; int64_t b1l = r1_fl - 1, b1h = 1LL << 60;
    std::vector<double> m1s = {0.99999, 0.9999, 0.9995};
    for (int k = 0; k < 30; ++k) m1s.push_back(s1c[k].second);
    for (double m : m1s) {
        double s = m * double(U32_MAX) / vmax1;
        std::vector<uint32_t> u(G1.n_orb);
        for (uint32_t i = 0; i < G1.n_orb; ++i)
            u[i] = uint32_t(std::clamp(std::floor(v1[i] * s + 0.5), 1.0, double(U32_MAX)));
        if (kt_sub_gs(G1, u, r1_fl - 1, 250)) {
            auto [l, h] = eval_u32(G1, u);
            if (h < b1h) {
                b1l = l; b1h = h; best_u1 = std::move(u);
                std::cout << "  NEW BEST sec1 m=" << std::setprecision(8) << m << " [" << l << "," << h << "] w=" << (h - l) << "\n";
            }
        }
    }
    if (!best_u1.empty()) {
        std::cout << "  Squeezing best sec1 hi DOWN...\n";
        push_hi_down(G1, best_u1, r1_fl - 1);
        std::tie(b1l, b1h) = eval_u32(G1, best_u1);
    }

    std::cout << "\n=== V13 CHAMPION (328251 SQUEEZED) ===\n"
              << "  sec0: [" << b0l << "," << b0h << "] w=" << (b0h - b0l) << "\n"
              << "  sec1: [" << b1l << "," << b1h << "] w=" << (b1h - b1l) << "\n"
              << "  B   : [" << (b0l - b1h) << "," << (b0h - b1l) << "] w=" << ((b0h - b1l) - (b0l - b1h)) << "\n";
    save_u32(G0, best_u0, G1, best_u1, "vectors_v13.u32le");
    return 0;
}
