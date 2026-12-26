# Development Log — PC-252 (Open 3x3x3 Bacon-Shor Cube)

All dates are 2026-12-26 (UTC). Personal paths, credentials, and cluster identifiers are omitted.

## 1. Scoping, Prior Art, and Literature Review
- Checked the live Physics Commons index and GitHub issues for `PC-252` (`PC-000252`, *Thermal self-correction in the three-dimensional Bacon-Shor Hamiltonian*). Confirmed zero prior submissions by `xiaohuang-6` on `PC-252`.
- Reviewed accepted prior community results `#503` (Dec 11, 2026, official `uint32` interval `[327593, 328861]`, width `1268`) and `#1061` (Dec 15, 2026, official `uint32` interval `[327280, 328251]`, width `971`; supplemental 128-bit proof `[0.32824844882692028227541532, 0.32824844882692028227541551] J`, width `1.9e-25 J`).
- Fetched and read primary open-access arXiv LaTeX sources: Bacon (`quant-ph/0506023v4`), Bravyi-Terhal (`0810.1983v2`), Chesi-Loss-Bravyi-Terhal (`0907.2807v2`), Pastawski-Kay-Schuch-Cirac (`0911.3843`), Burton (`1801.03243v1`, periodic 27-qubit compass cube gap `60.295471 - 59.757677 = 0.53779 J`), Li-von Keyserlingk-Zhu-Jochym-O'Connor (`2305.06389v2`), Gu et al. (`2510.06659v2`), Williamson (`2510.09218`), and Balasubramanian-Davydova-Lin (`2605.10943`).
- Verified that the external PC-252 verifier is an exact-integer `uint32le` Collatz-Wielandt checker (`SCALE = 10^6`) on the open $3 \times 3 \times 3$ cube (`A_p = 36I - H_p/J`, $2^{22}$ states per sector), not a Lean 4 formalization.

## 2. FP64 Symmetry-Reduced Diagnostics and Bug Fix
- Exploited exact lattice reflection symmetries: $G_0 = G_2 = \langle R_x, R_y, R_z \rangle$ (order 8, `530,688` orbits) and $G_1 = \langle R_y, R_z \rangle$ (order 4, `1,055,232` orbits), verifying that $R_z$ swaps the $Z$ stabilizers $S_0 \leftrightarrow S_1$ and preserves $\langle S_0, S_1 \rangle$.
- **Bug caught and fixed:** An initial unreorthogonalized Lanczos restart converged to a spurious ghost eigenvalue (`~77.45` instead of `77.900126718`), and an initial eigenvector sign check returned negative entries in sectors 1 and 2. Both were cancelled and replaced in `src/solve_sym_fp.cpp` with two-pass full Modified Gram-Schmidt reorthogonalization (`M = 35`), positive $D$-inner-product sign orientation, 80 Chebyshev polish steps, and 10 positive power iterations.
- Results (`results/fp64_diagnostics.json`, uncertified FP64): Collatz-Wielandt widths `2.27e-13` to `3.55e-13`; exact self-duality check in sector 0 (`<H_XX>/J = -20.95006335914026`, `<H_ZZ>/J = -20.95006335914492`); intra-sector gaps `1.5110`, `2.0078`, `2.9042 J`; dynamic ranges `89,004`, `18,843`, `9,815`; single-site $Z$ transition matrix elements `0.6722` to `0.8312` (boundary plane $x=0$).
- Naive `round(mult = 1.0)` quantization reproduced `#503` exactly: `[327593, 328861]` (width `1268`).

## 3. Exact 70-Digit Integer Proof (`Q63.256` + GMP)
- Initial GMP `mpf_t` prototype (`352`-bit) hit container/syntax issues and single-threaded slowdown when an environment script reset `OMP_NUM_THREADS=1`; replaced by fixed-width 320-bit signed fixed-point arithmetic (`Q63.256`, `src/certify_exact_fix320.cpp`) with `OMP_NUM_THREADS=2` set after sourcing the environment.
- Exhaustive orbit-lumping and detailed-balance checks passed on all three sectors (`lump=PASS db=PASS`). Running 550 Chebyshev steps on conservative spectral intervals `[-5.6, 76.44]`, `[-6.6, 75.62]`, and `[-7.6, 74.59]` plus 4 positive power steps produced strictly positive 33-byte-per-entry orbit witnesses (`nonpos_clamped = 0` in all 3 sectors; runtime `7m22s`).
- Exact certified intervals at scale $10^{70}$ (`results/exact_cert_receipt.json`):
  - $\rho(A_0)$ width `6`, $\rho(A_1)$ width `3`, $\rho(A_2)$ width `1`.
  - $B/J = (E(1) - E(0))/J$ width `9` $\times 10^{-70}$ (agrees with `#1061` on all 25 prior digits; `2.11e44x` tighter than `#1061` and `1.41e66x` tighter than `#503`).
  - $(E(2) - E(0))/J$ width `7` $\times 10^{-70}$.
- Independently verified with zero floating-point operations directly over all $3 \times 2^{22} = 12{,}582{,}912$ basis states by `src/independent_verify_gmp.cpp` reading `results/exact_V{0,1,2}.bin`, matching every digit identically.

## 4. Optimal `uint32le` Certificate Evolution and Slack-Budget Analysis
- Early Jacobi projection and non-monotone queue prototypes (`v1`–`v3`) stalled trying to clip extreme entries. Switching to monotone Knaster-Tarski super-/sub-solution iteration (`v4`, `v5`) immediately reached `77900128` (`dh=1`) on sector 0 and `77571877` (`dl=1`) on sector 1, yielding `barrier_upper = 328251`.
- Defect-annihilation heuristics targeting the scaling floor `328249` (`dh=0` at `77900127`, `dl=0` at `77571878`) ran through `v6`–`v12` (fixing an unbounded step-jump bug found in `v8`). The best hybrid `v12` runs stalled at `659` residual violating orbits (`L1/1e6 = 27507.6`) on sector 0 and `10,110` (`L1/1e6 = 39270.8`) on sector 1.
- Exact Perron slack-budget audit (`src/exact_slack_audit.cpp`) explained the gap: relative to random-rounding half-slack `<v*, 0.5*(rho - d)>`, `dh=0` allows only `0.2179x` (`3,117.36` vs `14,308.1`) and `dl=0` allows `0.5755x` (`10,855.5` vs `18,863.3`), whereas `dh=1` allows `0.9913x` and `dl=1` allows `2.7112x`. Infeasibility of `328249`/`328250` is **not** claimed.
- `src/opt_u32_v13_all.cpp` (runtime `4m13s`) combined Diophantine scale-factor screening with neighbor-compensated integer squeezing:
  - Sector 0 (`m = 0.98375` + `push_lo_up`): `[77899387, 77900128]` (width `741`).
  - Sector 1 (`m = 0.99029` + `push_hi_down`): `[77571877, 77572073]` (width `196`).
  - Combined official verdict (`results/check_output.txt`): `valid=true`, `level="A"`, `milestone="L3"`, `score=328251`, `barrier_lower=327314`, `barrier_upper=328251` (width `937`, strictly nested inside `#1061` with `+34` lower and `-34` width).
- A follow-up 200k-grid search (`src/opt_u32_v14_dioph.cpp`, runtime `5m12s`) achieved width `195` on sector 1 (`77572072`) but only `775` on sector 0 (`77899353`, fewer sweeps than `v13`), giving `[327281, 328251]` (width `970`). The superior `v13` artifact was retained as `submission/vectors.u32le`.

## 5. Verification, Tamper Testing, and Reproducibility Gates
- `src/audit_u32_and_exact.py`: verified Hamiltonians/stabilizers/symmetries from first principles, full-$2^{22}$ `uint32le` Collatz-Wielandt bounds, and 70-digit receipt consistency (`PASS`).
- `src/tamper_test.py`: verified `16/16` adversarial tamper rejections against the unmodified official checker (missing/truncated/extended/symlink vector files, zero entries in sectors 0 and 1, extra/duplicate JSON keys, bool/float/out-of-range/nonfinite/giant integers, two-site jump, wrong endpoint, unknown method). An initial draft used swapped-sector payloads as test 06; because swapped positive vectors remain a mathematically valid non-tight Collatz-Wielandt enclosure, test 06 was replaced by `06_symlink_vectors`, and swapped sectors were retained as a soundness check (`valid=True`, `improves_record=False`, `[0, 4000000]`). A cross-filesystem `os.link` error was fixed by creating the temporary test directory alongside `submission/`.
- Double-run `sh verify.sh` executed cleanly and verified byte-identical output across repeated runs, including full-$2^{22}$ pure-GMP verification of `results/exact_V{0,1,2}.bin` (final clean-clone confirmation recorded in the submission issue).
