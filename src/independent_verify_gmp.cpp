#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <gmp.h>
#include <omp.h>

// Zero-solver independent GMP verifier for PC-252 exact integer orbit vectors.
// Reconstructs the 27-qubit cube Hamiltonian from scratch, verifies exact orbit lumping
// over all 2^22 states, reads exact_V{0,1,2}.bin, checks strict positivity, and computes
// exact integer Collatz-Wielandt bounds using pure mpz_fdiv_q / mpz_cdiv_q.

static constexpr uint32_t STATES = 1u << 22;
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
        uint32_t flip = (1u << ZZ_EDGES[e].first) | (1u << ZZ_EDGES[e].second);
        for (int i = 0; i < 2; ++i) if (flip & (1u << PINNED[i])) flip ^= Z_STAB[i];
        uint32_t out = 0;
        for (int off = 0; off < 22; ++off) out |= ((flip >> FREE_BITS[off]) & 1u) << off;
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

static std::pair<std::string, std::string> verify_sector(int sector, bool sym_x,
                                                         const std::string& bin_path,
                                                         int scale_exp) {
    std::vector<uint32_t> canon(STATES), orbit_of(STATES), rep;
    std::vector<uint8_t> diag;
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
    uint32_t n_orb = 0;
    for (uint32_t i = 0; i < STATES; ++i) {
        if (canon[i] == i) {
            orbit_of[i] = n_orb++;
            rep.push_back(i);
            diag.push_back(cfg_diag(unpack_cfg(i, sector)));
        } else orbit_of[i] = orbit_of[canon[i]];
    }
    // Load exact integer orbit vector
    std::ifstream fin(bin_path, std::ios::binary);
    if (!fin) { std::cerr << "Missing " << bin_path << "\n"; std::exit(2); }
    uint32_t hdr[2] = {0, 0};
    fin.read(reinterpret_cast<char*>(hdr), sizeof(hdr));
    if (hdr[0] != n_orb) { std::cerr << "n_orb mismatch: " << hdr[0] << " vs " << n_orb << "\n"; std::exit(2); }
    uint32_t bpe = hdr[1];
    std::vector<uint8_t> raw(size_t(n_orb) * bpe);
    fin.read(reinterpret_cast<char*>(raw.data()), raw.size());
    if (size_t(fin.gcount()) != raw.size()) { std::cerr << "Truncated " << bin_path << "\n"; std::exit(2); }

    mpz_t* V = new mpz_t[n_orb];
    int nonpos = 0;
    for (uint32_t i = 0; i < n_orb; ++i) {
        mpz_init(V[i]);
        mpz_import(V[i], bpe, -1, 1, 0, 0, raw.data() + size_t(i) * bpe);
        if (mpz_sgn(V[i]) <= 0) nonpos++;
    }
    if (nonpos != 0) { std::cerr << "Non-positive entries: " << nonpos << "\n"; std::exit(2); }

    // Exhaustively evaluate Collatz-Wielandt DIRECTLY over ALL 2^22 = 4,194,304 states
    // (NOT even trusting a pre-built orbit adjacency table!)
    mpz_t SCALE_Z, cw_lo, cw_hi;
    mpz_inits(SCALE_Z, cw_lo, cw_hi, nullptr);
    mpz_ui_pow_ui(SCALE_Z, 10, scale_exp);
    bool first = true;
    #pragma omp parallel
    {
        mpz_t img, lo, hi, llo, lhi;
        mpz_inits(img, lo, hi, llo, lhi, nullptr);
        bool lfirst = true;
        #pragma omp for schedule(static)
        for (uint32_t s = 0; s < STATES; ++s) {
            uint32_t oid = orbit_of[s];
            uint8_t d = cfg_diag(unpack_cfg(s, sector));
            mpz_mul_ui(img, V[oid], d);
            for (int e = 0; e < 36; ++e)
                mpz_add(img, img, V[orbit_of[s ^ ZZ_FLIPS[e]]]);
            mpz_mul(img, img, SCALE_Z);
            mpz_fdiv_q(lo, img, V[oid]);
            mpz_cdiv_q(hi, img, V[oid]);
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
    char* slo = mpz_get_str(nullptr, 10, cw_lo);
    char* shi = mpz_get_str(nullptr, 10, cw_hi);
    std::string rlo(slo), rhi(shi);
    std::free(slo); std::free(shi);
    std::cout << "FULL-2^22 VERIFY sector=" << sector << " states=4194304 lo=" << rlo << " hi=" << rhi << "\n";
    for (uint32_t i = 0; i < n_orb; ++i) mpz_clear(V[i]);
    delete[] V;
    mpz_clears(SCALE_Z, cw_lo, cw_hi, nullptr);
    return {rlo, rhi};
}

int main(int argc, char** argv) {
    int scale_exp = (argc > 1) ? std::atoi(argv[1]) : 80;
    init_model();
    auto [lo0, hi0] = verify_sector(0, true,  "exact_V0.bin", scale_exp);
    auto [lo1, hi1] = verify_sector(1, false, "exact_V1.bin", scale_exp);
    auto [lo2, hi2] = verify_sector(2, true,  "exact_V2.bin", scale_exp);
    mpz_t z0l, z0h, z1l, z1h, z2l, z2h, bl, bh, d2l, d2h;
    mpz_inits(z0l, z0h, z1l, z1h, z2l, z2h, bl, bh, d2l, d2h, nullptr);
    mpz_set_str(z0l, lo0.c_str(), 10); mpz_set_str(z0h, hi0.c_str(), 10);
    mpz_set_str(z1l, lo1.c_str(), 10); mpz_set_str(z1h, hi1.c_str(), 10);
    mpz_set_str(z2l, lo2.c_str(), 10); mpz_set_str(z2h, hi2.c_str(), 10);
    mpz_sub(bl, z0l, z1h); mpz_sub(bh, z0h, z1l);
    mpz_sub(d2l, z0l, z2h); mpz_sub(d2h, z0h, z2l);
    gmp_printf("INDEPENDENT_FULL_2^22_BARRIER_LO=%Zd\nINDEPENDENT_FULL_2^22_BARRIER_HI=%Zd\n", bl, bh);
    gmp_printf("INDEPENDENT_FULL_2^22_E2_LO=%Zd\nINDEPENDENT_FULL_2^22_E2_HI=%Zd\n", d2l, d2h);
    mpz_clears(z0l, z0h, z1l, z1h, z2l, z2h, bl, bh, d2l, d2h, nullptr);
    return 0;
}
