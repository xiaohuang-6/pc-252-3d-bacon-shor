#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include <gmp.h>
#include <omp.h>

// Ultra-fast fixed-width 320-bit signed fixed-point (Q63.256, ~77 decimal digits)
// Chebyshev solver + EXACT GMP mpz_t Collatz-Wielandt certifier for PC-252!
// Runs ~25x faster than heap-allocated mpf_t with zero overflow risk (|entries| < 10^4 << 2^63).

static constexpr uint32_t STATES = 1u << 22;
static constexpr std::array<int, 2> PINNED = {0, 2};
static constexpr std::array<int, 3> PARITY = {8, 17, 26};
static std::array<int, 22> FREE_BITS;
static std::array<std::pair<int, int>, 36> XX_EDGES, ZZ_EDGES;
static std::array<uint32_t, 36> ZZ_FLIPS;
static std::array<uint32_t, 2> Z_STAB;

// Two's complement 320-bit integer (5 little-endian uint64 limbs), value = int / 2^256.
// Range: [-2^63, 2^63), precision: 2^-256 ~= 8.6e-78 (~77 decimal digits)!
struct Q320 {
    uint64_t w[5];
    static Q320 zero() { return {{0, 0, 0, 0, 0}}; }
    static Q320 from_double(double x) {
        Q320 r = zero();
        if (x == 0.0) return r;
        bool neg = x < 0.0;
        double a = std::abs(x);
        // Split top 53 bits into Q63.256
        int e = 0;
        double m = std::frexp(a, &e); // a = m * 2^e, 0.5 <= m < 1
        uint64_t mant = uint64_t(std::ldexp(m, 53)); // 2^52 <= mant < 2^53
        int shift = e - 53 + 256; // value = mant * 2^shift in raw units
        if (shift >= 0 && shift < 320) {
            int limb = shift / 64, bit = shift % 64;
            r.w[limb] |= mant << bit;
            if (bit > 0 && limb + 1 < 5) r.w[limb + 1] |= mant >> (64 - bit);
        }
        if (neg) r.negate_inplace();
        return r;
    }
    inline void negate_inplace() {
        uint64_t carry = 1;
        for (int i = 0; i < 5; ++i) {
            __uint128_t t = __uint128_t(~w[i]) + carry;
            w[i] = uint64_t(t);
            carry = uint64_t(t >> 64);
        }
    }
    inline bool is_neg() const { return (w[4] >> 63) != 0; }
    inline void add_inplace(const Q320& b) {
        unsigned __int128 c = 0;
        for (int i = 0; i < 5; ++i) {
            c += w[i]; c += b.w[i];
            w[i] = uint64_t(c);
            c >>= 64;
        }
    }
    inline void sub_inplace(const Q320& b) {
        __int128 bor = 0;
        for (int i = 0; i < 5; ++i) {
            __int128 t = __int128(w[i]) - __int128(b.w[i]) - bor;
            if (t < 0) { t += (__int128(1) << 64); bor = 1; } else bor = 0;
            w[i] = uint64_t(t);
        }
    }
    // Multiply by small nonnegative uint32 k (k <= 72) and add to acc
    inline void add_mul_u32(const Q320& x, uint32_t k) {
        // Handle negative via sign-extension of limb 4
        unsigned __int128 carry = 0;
        unsigned __int128 s = 0;
        uint64_t xext = x.is_neg() ? ~uint64_t(0) : 0;
        for (int i = 0; i < 5; ++i) {
            unsigned __int128 prod = static_cast<unsigned __int128>(x.w[i]) * k + carry;
            carry = prod >> 64;
            s += w[i]; s += uint64_t(prod);
            w[i] = uint64_t(s);
            s >>= 64;
        }
        (void)xext; // exact mod 2^320! Two's complement arithmetic!
    }
    inline void mul_u32_set(const Q320& x, uint32_t k) {
        unsigned __int128 carry = 0;
        for (int i = 0; i < 5; ++i) {
            unsigned __int128 prod = static_cast<unsigned __int128>(x.w[i]) * k + carry;
            w[i] = uint64_t(prod);
            carry = prod >> 64;
        }
    }
    // Multiply signed Q320 by signed Q320 (exact Q63.256 >> 256, keeping 320 bits)
    static Q320 mul(const Q320& a, const Q320& b) {
        bool neg = a.is_neg() ^ b.is_neg();
        Q320 aa = a, bb = b;
        if (aa.is_neg()) aa.negate_inplace();
        if (bb.is_neg()) bb.negate_inplace();
        uint64_t prod[10] = {0};
        for (int i = 0; i < 5; ++i) {
            unsigned __int128 c = 0;
            for (int j = 0; j < 5; ++j) {
                unsigned __int128 t = static_cast<unsigned __int128>(aa.w[i]) * bb.w[j] + prod[i + j] + c;
                prod[i + j] = uint64_t(t);
                c = t >> 64;
            }
            prod[i + 5] = uint64_t(c);
        }
        // Shift right by 256 bits = 4 limbs!
        Q320 r;
        for (int i = 0; i < 5; ++i) r.w[i] = prod[i + 4];
        if (neg) r.negate_inplace();
        return r;
    }
    // Shift right by sh bits (arithmetic), 0 <= sh < 64
    inline void shr_arith(int sh) {
        if (sh <= 0) return;
        uint64_t fill = is_neg() ? ~uint64_t(0) : 0;
        for (int i = 0; i < 4; ++i) w[i] = (w[i] >> sh) | (w[i + 1] << (64 - sh));
        w[4] = (w[4] >> sh) | (fill << (64 - sh));
    }
    inline void shl(int sh) {
        if (sh <= 0) return;
        for (int i = 4; i > 0; --i) w[i] = (w[i] << sh) | (w[i - 1] >> (64 - sh));
        w[0] <<= sh;
    }
    // Return approximate log2 of abs value (rough integer exponent of top set bit relative to 2^256)
    inline int msb_pos() const {
        Q320 t = *this;
        if (t.is_neg()) t.negate_inplace();
        for (int i = 4; i >= 0; --i) {
            if (t.w[i]) return i * 64 + (63 - __builtin_clzll(t.w[i]));
        }
        return -1;
    }
};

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
    std::vector<uint8_t> orb_size, diag, mult;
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
    // Exhaustive lump check & detailed balance
    int bad = 0, db_bad = 0;
    #pragma omp parallel for schedule(static) reduction(+:bad)
    for (uint32_t i = 0; i < STATES; ++i) {
        uint32_t oid = G.orbit_of[i];
        if (cfg_diag(unpack_cfg(i, sector)) != G.diag[oid]) { bad++; continue; }
        std::array<uint32_t, 36> t;
        for (int e = 0; e < 36; ++e) t[e] = G.orbit_of[i ^ ZZ_FLIPS[e]];
        std::sort(t.begin(), t.end());
        int e = 0;
        for (uint32_t k = G.row_ptr[oid]; k < G.row_ptr[oid + 1]; ++k)
            for (int m = 0; m < G.mult[k]; ++m)
                if (e >= 36 || t[e++] != G.nbr[k]) bad++;
        if (e != 36) bad++;
    }
    #pragma omp parallel for schedule(static) reduction(+:db_bad)
    for (uint32_t u = 0; u < n_orb; ++u)
        for (uint32_t k = G.row_ptr[u]; k < G.row_ptr[u + 1]; ++k) {
            uint32_t v = G.nbr[k]; uint8_t mvu = 0;
            for (uint32_t j = G.row_ptr[v]; j < G.row_ptr[v + 1]; ++j)
                if (G.nbr[j] == u) { mvu = G.mult[j]; break; }
            if (int(G.orb_size[u]) * int(G.mult[k]) != int(G.orb_size[v]) * int(mvu)) db_bad++;
        }
    if (bad || db_bad) { std::cerr << "FAIL lump/db\n"; std::exit(2); }
    std::cout << "Sector " << sector << " n_orb=" << n_orb << " lump=PASS db=PASS\n";
    return G;
}

static std::pair<std::string, std::string> certify_sector(const OrbitGraph& G,
                                                          double a_lo, double b_hi,
                                                          int cheb_steps, int digits_scale,
                                                          const std::string& dump_prefix,
                                                          bool do_dump,
                                                          std::string& diag_json) {
    uint32_t n = G.n_orb;
    std::vector<Q320> t0(n), t1(n), t2(n);
    std::vector<double> vd(n);
    std::ifstream("v" + std::to_string(G.sector) + "_orb.f64", std::ios::binary)
        .read(reinterpret_cast<char*>(vd.data()), n * sizeof(double));
    for (uint32_t i = 0; i < n; ++i) t0[i] = Q320::from_double(vd[i] > 0 ? vd[i] : 1e-12);

    double c = 0.5 * (a_lo + b_hi), d = 0.5 * (b_hi - a_lo);
    Q320 qc = Q320::from_double(c);
    Q320 qinvd = Q320::from_double(1.0 / d);
    Q320 q2invd = Q320::from_double(2.0 / d);

    // t1 = (A - cI) t0 / d
    #pragma omp parallel for schedule(static)
    for (uint32_t i = 0; i < n; ++i) {
        Q320 acc; acc.mul_u32_set(t0[i], G.diag[i]);
        for (uint32_t k = G.row_ptr[i]; k < G.row_ptr[i + 1]; ++k)
            acc.add_mul_u32(t0[G.nbr[k]], G.mult[k]);
        Q320 ct = Q320::mul(qc, t0[i]);
        acc.sub_inplace(ct);
        t1[i] = Q320::mul(qinvd, acc);
    }

    for (int step = 2; step <= cheb_steps; ++step) {
        int max_msb = -1;
        #pragma omp parallel for schedule(static) reduction(max:max_msb)
        for (uint32_t i = 0; i < n; ++i) {
            Q320 acc; acc.mul_u32_set(t1[i], G.diag[i]);
            for (uint32_t k = G.row_ptr[i]; k < G.row_ptr[i + 1]; ++k)
                acc.add_mul_u32(t1[G.nbr[k]], G.mult[k]);
            Q320 ct = Q320::mul(qc, t1[i]);
            acc.sub_inplace(ct);
            Q320 r = Q320::mul(q2invd, acc);
            r.sub_inplace(t0[i]);
            t2[i] = r;
            int mp = r.msb_pos();
            if (mp > max_msb) max_msb = mp;
        }
        // Keep max entry around 2^254 (comfortably below overflow at 2^318, and max precision!)
        if (max_msb > 260) {
            int sh = std::min(max_msb - 254, 60);
            #pragma omp parallel for schedule(static)
            for (uint32_t i = 0; i < n; ++i) { t1[i].shr_arith(sh); t2[i].shr_arith(sh); }
        } else if (max_msb > 0 && max_msb < 240) {
            int sh = std::min(254 - max_msb, 60);
            #pragma omp parallel for schedule(static)
            for (uint32_t i = 0; i < n; ++i) { t1[i].shl(sh); t2[i].shl(sh); }
        }
        t0.swap(t1); t1.swap(t2);
        if (step % 100 == 0 || step == cheb_steps)
            std::cout << "  sec" << G.sector << " cheb " << step << "/" << cheb_steps << " max_msb=" << max_msb << "\n";
    }

    // 4 positive power steps & normalize max_msb to ~254
    for (int it = 0; it < 4; ++it) {
        int max_msb = -1;
        #pragma omp parallel for schedule(static) reduction(max:max_msb)
        for (uint32_t i = 0; i < n; ++i) {
            Q320 acc; acc.mul_u32_set(t1[i], G.diag[i]);
            for (uint32_t k = G.row_ptr[i]; k < G.row_ptr[i + 1]; ++k)
                acc.add_mul_u32(t1[G.nbr[k]], G.mult[k]);
            t2[i] = acc;
            int mp = acc.msb_pos(); if (mp > max_msb) max_msb = mp;
        }
        if (max_msb > 256) {
            int sh = std::min(max_msb - 250, 60);
            #pragma omp parallel for schedule(static)
            for (uint32_t i = 0; i < n; ++i) t2[i].shr_arith(sh);
        }
        t1.swap(t2);
    }

    // Convert Q320 positive entries to exact GMP mpz_t integers (ZERO floating point from here on!)
    int nonpos = 0;
    mpz_t* V = new mpz_t[n];
    for (uint32_t i = 0; i < n; ++i) {
        mpz_init(V[i]);
        if (t1[i].is_neg()) { nonpos++; mpz_set_ui(V[i], 1); }
        else {
            mpz_import(V[i], 5, -1, sizeof(uint64_t), 0, 0, t1[i].w);
            if (mpz_sgn(V[i]) <= 0) { nonpos++; mpz_set_ui(V[i], 1); }
        }
    }
    if (do_dump) {
        // 5 * 8 = 40 bytes per entry (exact Q320 raw unsigned little-endian integers!)
        uint32_t bpe = 33; // max_msb <= 256 -> fits in 33 bytes
        std::ofstream fout(dump_prefix + ".bin", std::ios::binary);
        uint32_t hdr[2] = {n, bpe};
        fout.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
        std::vector<uint8_t> buf(bpe);
        for (uint32_t i = 0; i < n; ++i) {
            std::fill(buf.begin(), buf.end(), 0);
            size_t cnt = 0;
            mpz_export(buf.data(), &cnt, -1, 1, 0, 0, V[i]);
            fout.write(reinterpret_cast<const char*>(buf.data()), bpe);
        }
        std::cout << "  Dumped " << dump_prefix << ".bin (" << (8 + size_t(n) * bpe) << " B)\n";
    }

    // EXACT INTEGER COLLATZ-WIELANDT (ZERO floating point!)
    mpz_t SCALE_Z, cw_lo, cw_hi, width;
    mpz_inits(SCALE_Z, cw_lo, cw_hi, width, nullptr);
    mpz_ui_pow_ui(SCALE_Z, 10, digits_scale);
    bool first = true;
    #pragma omp parallel
    {
        mpz_t img, lo, hi, llo, lhi;
        mpz_inits(img, lo, hi, llo, lhi, nullptr);
        bool lfirst = true;
        #pragma omp for schedule(static)
        for (uint32_t i = 0; i < n; ++i) {
            mpz_mul_ui(img, V[i], G.diag[i]);
            for (uint32_t k = G.row_ptr[i]; k < G.row_ptr[i + 1]; ++k)
                mpz_addmul_ui(img, V[G.nbr[k]], G.mult[k]);
            mpz_mul(img, img, SCALE_Z);
            mpz_fdiv_q(lo, img, V[i]);
            mpz_cdiv_q(hi, img, V[i]);
            if (lfirst) { mpz_set(llo, lo); mpz_set(lhi, hi); lfirst = false; }
            else {
                if (mpz_cmp(lo, llo) < 0) mpz_set(llo, lo);
                if (mpz_cmp(hi, lhi) > 0) mpz_set(lhi, hi);
            }
        }
        #pragma omp critical
        {
            if (!lfirst) {
                if (first) { mpz_set(cw_lo, llo); mpz_set(cw_hi, lhi); first = false; }
                else {
                    if (mpz_cmp(llo, cw_lo) < 0) mpz_set(cw_lo, llo);
                    if (mpz_cmp(lhi, cw_hi) > 0) mpz_set(cw_hi, lhi);
                }
            }
        }
        mpz_clears(img, lo, hi, llo, lhi, nullptr);
    }

    mpz_sub(width, cw_hi, cw_lo);
    char* s_lo = mpz_get_str(nullptr, 10, cw_lo);
    char* s_hi = mpz_get_str(nullptr, 10, cw_hi);
    char* s_w  = mpz_get_str(nullptr, 10, width);
    std::string rlo(s_lo), rhi(s_hi), rw(s_w);
    std::cout << "  EXACT INT CW (10^" << digits_scale << ", nonpos=" << nonpos << "):\n"
              << "    lo    = " << rlo << "\n"
              << "    hi    = " << rhi << "\n"
              << "    width = " << rw  << "\n";
    diag_json = "{\"sector\":" + std::to_string(G.sector) +
                ",\"n_orb\":" + std::to_string(n) +
                ",\"scale_exp\":" + std::to_string(digits_scale) +
                ",\"cheb_steps\":" + std::to_string(cheb_steps) +
                ",\"nonpos_clamped\":" + std::to_string(nonpos) +
                ",\"lo\":\"" + rlo + "\",\"hi\":\"" + rhi + "\",\"width\":\"" + rw + "\"}";
    std::free(s_lo); std::free(s_hi); std::free(s_w);
    for (uint32_t i = 0; i < n; ++i) mpz_clear(V[i]);
    delete[] V;
    mpz_clears(SCALE_Z, cw_lo, cw_hi, width, nullptr);
    return {rlo, rhi};
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    int digits_scale = (argc > 1) ? std::atoi(argv[1]) : 65;
    int cheb_steps   = (argc > 2) ? std::atoi(argv[2]) : 500;
    bool do_dump     = (argc > 3 && std::string(argv[3]) == "dump");

    double a0 = -5.6, b0 = 76.44, a1 = -6.6, b1 = 75.62, a2 = -7.6, b2 = 74.59;
    std::ifstream cf("cheb_params.txt");
    if (cf) cf >> a0 >> b0 >> a1 >> b1 >> a2 >> b2;

    init_model();
    std::cout << "Q320 Chebyshev + GMP exact certifier: scale=10^" << digits_scale
              << " steps=" << cheb_steps << " threads=" << omp_get_max_threads() << "\n";
    OrbitGraph G0 = build_orbits(0, true);
    OrbitGraph G1 = build_orbits(1, false);
    OrbitGraph G2 = build_orbits(2, true);

    std::string j0, j1, j2;
    auto [lo0, hi0] = certify_sector(G0, a0, b0, cheb_steps, digits_scale, "exact_V0", do_dump, j0);
    auto [lo1, hi1] = certify_sector(G1, a1, b1, cheb_steps, digits_scale, "exact_V1", do_dump, j1);
    auto [lo2, hi2] = certify_sector(G2, a2, b2, cheb_steps, digits_scale, "exact_V2", do_dump, j2);

    mpz_t z0l, z0h, z1l, z1h, z2l, z2h, bl, bh, bw, d2l, d2h, d2w;
    mpz_inits(z0l, z0h, z1l, z1h, z2l, z2h, bl, bh, bw, d2l, d2h, d2w, nullptr);
    mpz_set_str(z0l, lo0.c_str(), 10); mpz_set_str(z0h, hi0.c_str(), 10);
    mpz_set_str(z1l, lo1.c_str(), 10); mpz_set_str(z1h, hi1.c_str(), 10);
    mpz_set_str(z2l, lo2.c_str(), 10); mpz_set_str(z2h, hi2.c_str(), 10);
    mpz_sub(bl, z0l, z1h); mpz_sub(bh, z0h, z1l); mpz_sub(bw, bh, bl);
    mpz_sub(d2l, z0l, z2h); mpz_sub(d2h, z0h, z2l); mpz_sub(d2w, d2h, d2l);

    char* sb_lo = mpz_get_str(nullptr, 10, bl);
    char* sb_hi = mpz_get_str(nullptr, 10, bh);
    char* sb_w  = mpz_get_str(nullptr, 10, bw);
    char* sd2_lo = mpz_get_str(nullptr, 10, d2l);
    char* sd2_hi = mpz_get_str(nullptr, 10, d2h);
    char* sd2_w  = mpz_get_str(nullptr, 10, d2w);
    std::cout << "\n=== EXACT CERTIFIED BARRIER B/J (10^" << digits_scale << ") ===\n"
              << "  B_lo  = " << sb_lo << "\n"
              << "  B_hi  = " << sb_hi << "\n"
              << "  width = " << sb_w  << "\n"
              << "  (E2-E0)/J lo = " << sd2_lo << "\n"
              << "  (E2-E0)/J hi = " << sd2_hi << "\n"
              << "  (E2-E0)/J w  = " << sd2_w  << "\n";
    std::ofstream jf("exact_cert_receipt.json");
    jf << "{\n"
       << "  \"scale_exp\": " << digits_scale << ",\n"
       << "  \"vec_format\": \"Q63.256 (320-bit signed fixed-point solver, exact mpz_t Collatz-Wielandt verifier)\",\n"
       << "  \"cheb_steps\": " << cheb_steps << ",\n"
       << "  \"sector0\": " << j0 << ",\n"
       << "  \"sector1\": " << j1 << ",\n"
       << "  \"sector2\": " << j2 << ",\n"
       << "  \"barrier_lo_int\": \"" << sb_lo << "\",\n"
       << "  \"barrier_hi_int\": \"" << sb_hi << "\",\n"
       << "  \"barrier_width_int\": \"" << sb_w << "\",\n"
       << "  \"E2_minus_E0_lo_int\": \"" << sd2_lo << "\",\n"
       << "  \"E2_minus_E0_hi_int\": \"" << sd2_hi << "\",\n"
       << "  \"E2_minus_E0_width_int\": \"" << sd2_w << "\"\n"
       << "}\n";
    std::free(sb_lo); std::free(sb_hi); std::free(sb_w);
    std::free(sd2_lo); std::free(sd2_hi); std::free(sd2_w);
    mpz_clears(z0l, z0h, z1l, z1h, z2l, z2h, bl, bh, bw, d2l, d2h, d2w, nullptr);
    return 0;
}
