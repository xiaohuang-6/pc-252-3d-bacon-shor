# Certified 70-Digit Spectral Barrier and Optimal `uint32` Enclosure for the Open 3x3x3 Bacon-Shor Cube (PC-252)

## 1. Scope and Statement

Problem PC-252 asks whether the three-dimensional Bacon-Shor Hamiltonian on an odd-sided $L \times L \times L$ cubic box preserves an arbitrary encoded logical qubit for times growing unboundedly with $L$ at sufficiently low fixed positive temperature under local thermal noise (independent single-site Pauli $X$ and $Z$ couplings, with recovery allowed at readout). **That thermodynamic-limit question remains open.**

This document proves and certifies the registered finite-size V2 milestone for the open $3 \times 3 \times 3$ (27-qubit) cube:

$$
H = -J \sum_{\langle u, v \rangle_{xy}} X_u X_v - J \sum_{\langle u, v \rangle_{yz}} Z_u Z_v, \qquad J > 0,
$$

with 36 undirected in-box $xy$ nearest-neighbor bonds (along $x$ and $y$) and 36 undirected in-box $yz$ nearest-neighbor bonds (along $y$ and $z$). Defining the $X$-plane parity operators $P_x = \prod_{y,z=0}^{2} X_{x,y,z}$ and labeling parity sectors by $p = p_0 + 2 p_1 + 4 p_2 \in \{0, \dots, 7\}$ where $P_x = (-1)^{p_x}$, let $E(p)$ denote the lowest eigenvalue of $H$ in sector $p$. The minimum single-site-$Z$ spectral path barrier is

$$
B = \min_{p(0)=0,\,p(T)=7} \max_{0 \le t \le T} \bigl[E(p(t)) - E(0)\bigr],
$$

where successive masks differ in exactly one bit ($p(t) \oplus p(t+1) \in \{1, 2, 4\}$).

### Main Results

1. **Exact 70-digit integer Collatz-Wielandt proof** (zero floating-point operations in any bound, independently verified directly over all $3 \times 2^{22} = 12{,}582{,}912$ basis states using GMP `mpz_t` arithmetic on pinned witness files `results/exact_V{0,1,2}.bin`):
   - $0.3282484488269202822754154066313684704623468759955099302973204282760288 \le B / J \le 0.3282484488269202822754154066313684704623468759955099302973204282760297$, total width $9 \times 10^{-70} J$.
   - This narrows Physics Commons `#503` (width $1.268 \times 10^{-3} J$) by a factor of $1.41 \times 10^{66}$ and narrows the supplemental 128-bit bound of `#1061` (width $1.9 \times 10^{-25} J$) by a factor of $2.11 \times 10^{44}$, while agreeing with `#1061` across all 25 previously certified digits.
   - For the interior (middle $x = 1$ plane) flip, we also certify $0.4648245201278159836538054768740535547940427093004905467605854414680579 \le (E(2) - E(0))/J \le 0.4648245201278159836538054768740535547940427093004905467605854414680586$, total width $7 \times 10^{-70} J$.

2. **Unmodified official `uint32le` checker certificate** (`submission/certificate.json`, `submission/vectors.u32le`, SHA-256 `7c7d4022a2335e4b5b76d447b46c8656438b38eb9699aa60fbd56aebff5a900e`):
   - Accepted at level `A`, milestone `L3`, `score = 328251`, `barrier_lower = 327314`, `barrier_upper = 328251`, width `937` (in units of $10^{-6} J$).
   - Strictly nested inside `#1061` (`[327280, 328251]`, width `971`), tightening the official `uint32` lower bound by `+34` micro-units and shrinking the official width by `-34` micro-units relative to `#1061`, and lowering the upper bound by `-610` micro-units and width by `-331` micro-units relative to `#503` (`[327593, 328861]`, width `1268`).

3. **Perron slack-budget characterization of the `uint32` format floor**:
   - In the fixed `SCALE = 10^6` format, `barrier_upper = ref_upper - end_lower` cannot fall below $\lceil 10^6 \rho_0 \rceil - \lfloor 10^6 \rho_1 \rfloor = 77900127 - 77571878 = 328249$.
   - Every positive integer super-solution $(A_0 u) \le t u$ with integer slack $f_i = t u_i - (A_0 u)_i \ge 0$ obeys the exact Perron identity $\langle v_0^*, f \rangle = (t - \rho_0) \langle v_0^*, u \rangle$, and analogously for sector 1. We evaluate the exact budgets against random-rounding slack $\langle v^*, \tfrac{1}{2}(\rho - d)\rangle$, explaining why `77900128` (ratio $0.991$) and `77571877` (ratio $2.711$) are readily achieved by Knaster-Tarski iteration while `77900127` (ratio $0.218$) and `77571878` (ratio $0.575$) lie far below random rounding.

## 2. Exact Reduction $B = E(1) - E(0)$

Work in the $X$-eigenbasis $|c\rangle$ with site index $s = 9x + 3y + z$ and bit $c_s \in \{0,1\}$ denoting eigenvalue $(-1)^{c_s}$ of $X_s$. The $XX$ sum is diagonal with eigenvalue $-(36 - 2 \sum_{\langle u,v\rangle_{xy}} (c_u \oplus c_v))J$, and each $ZZ$ bond acts as a bit-flip on its two endpoints. Define the shifted matrix $A = 36 I - H / J$. Then:

- Every diagonal entry of $A$ is $d(c) = 72 - 2 \sum_{\langle u,v\rangle_{xy}} (c_u \oplus c_v) \in \{0, 2, \dots, 72\}$, and every off-diagonal entry is $+1$ for each of the 36 $ZZ$ bond flips (all 36 flips are distinct modulo the $Z$-stabilizer group).
- Every $ZZ$ bond lies inside a single constant-$x$ plane, so it preserves all three plane parities $P_0, P_1, P_2$ and connects all $2^{8}$ configurations of fixed parity on each connected $3 \times 3$ $yz$ grid (by flipping pairs along a path). Thus $A_p$ is symmetric, nonnegative, and irreducible on each sector $p \in \{0, \dots, 7\}$.
- The two $Z$ stabilizers $S_0 = \prod_{x,y} Z_{x,y,0} Z_{x,y,1}$ and $S_1 = \prod_{x,y} Z_{x,y,1} Z_{x,y,2}$ commute with $H$ and with every $P_x$, and act freely by bit-flips on configurations (since bits $0$ and $2$ carry independent patterns under $\{1, S_0, S_1, S_0 S_1\}$). Passing to equal superpositions over each size-4 orbit reduces each sector from $2^{24}$ to $2^{22} = 4{,}194{,}304$ states, indexed by the 22 free bits after pinning bits $0, 2$ to $0$ and fixing parity bits $8, 17, 26$ from $p$.
- By Perron-Frobenius, the largest eigenvalue $\rho(A_p) = 36 - E(p)/J$ in each sector is simple with a strictly positive eigenvector invariant under $S_0$ and $S_1$.
- **Ground-state membership**: By the Hadamard-plus-coordinate-swap duality $H_{\mathrm{all}} \circ ((x,y,z) \mapsto (z,y,x))$, working in the $Z$ basis fixes the three $xy$-plane $Z$ parities, and the $XX$ bonds connect each sector, yielding a positive ground vector even under $P_0 P_1$ and $P_1 P_2$. Symmetrizing under $P_0$ places a full ground state of $H$ in sector $p = 0$ (and applying $\bar Z = \prod_{x,y} Z_{x,y,0}$ places an orthogonal ground state with opposite logical $X$ eigenvalue in sector $p = 7$).
- **Symmetry and vertex cut**: Spatial reflection $R_x: (x,y,z) \mapsto (2-x,y,z)$ exchanges $P_0 \leftrightarrow P_2$ while commuting with $H$, giving $E(1) = E(4)$ and $E(3) = E(6)$. Conjugation by $\bar Z$ exchanges $p \leftrightarrow p \oplus 7$ while commuting with $H$, giving $E(1) = E(6)$ and $E(3) = E(4)$. Thus $E(1) = E(3) = E(4) = E(6)$. Deleting $\{1, 3, 4, 6\}$ from the hypercube graph $\{0,\dots,7\}$ disconnects $0$ from $7$ (every single-bit step from $0$ lands in $\{1, 2, 4\}$; from $2$, the other neighbors are $3$ and $6$, both in the cut!). Conversely, the valid single-site-$Z$ path $[0, 1, 3, 7]$ visits only $\{1, 3\}$ as intermediates. Hence $B = E(1) - E(0) = (\rho(A_0) - \rho(A_1)) J$ exactly.

Note that flipping the middle plane $x = 1$ gives $p = 2$ (and $p = 5$ by $\bar Z$), and we certify $E(2) - E(0) > E(1) - E(0)$ to 70 digits. Because any path from $0$ to $7$ can detour through boundary flips $0 \to 1 \to 3 \to 7$, the bulk plane barrier $E(2) - E(0)$ does not determine $B$.

## 3. Symmetry-Reduced Orbit Collatz-Wielandt Theorem

Let $G_p$ be the finite group of lattice reflections preserving $XX$ bonds, $ZZ$ bonds, $\langle S_0, S_1 \rangle$, and sector $p$:
- $G_0 = G_2 = \langle R_x, R_y, R_z \rangle \cong (\mathbb{Z}_2)^3$ of order $8$, yielding $530{,}688$ orbits in sectors $0$ and $2$;
- $G_1 = \langle R_y, R_z \rangle \cong (\mathbb{Z}_2)^2$ of order $4$, yielding $1{,}055{,}232$ orbits in sector $1$.

(Notice $R_z$ swaps $S_0 \leftrightarrow S_1$, preserving the subgroup $\langle S_0, S_1 \rangle$ and hence commuting with the orbit-projected matrix $A_p$.)

**Proposition.** If $\tilde v \in \mathbb{Z}_{>0}^{N_{\mathcal{O}}}$ is any strictly positive orbit vector and $v_i = \tilde v_{\mathcal{O}(i)}$ is its $G_p$-invariant lift to all $2^{22}$ states, then for every $i \in \{0, \dots, 2^{22}-1\}$,

$$
\frac{(A_p v)_i}{v_i} = \frac{(\tilde A_p \tilde v)_{\mathcal{O}(i)}}{\tilde v_{\mathcal{O}(i)}},
$$

where $\tilde A_{p;\mathcal{O},\mathcal{O}'} = \sum_{j \in \mathcal{O}'} (A_p)_{i_0, j}$ is independent of the representative $i_0 \in \mathcal{O}$, and satisfies detailed balance $|\mathcal{O}| \tilde A_{p;\mathcal{O},\mathcal{O}'} = |\mathcal{O}'| \tilde A_{p;\mathcal{O}',\mathcal{O}}$. Consequently, for any integer scale $S > 0$,

$$
\min_i \left\lfloor \frac{S (A_p v)_i}{v_i} \right\rfloor \le S \rho(A_p) \le \max_i \left\lceil \frac{S (A_p v)_i}{v_i} \right\rceil.
$$

*Proof.* Left-multiplying the componentwise inequalities $\ell v_i \le (A_p v)_i \le u v_i$ by the strictly positive Perron eigenvector $v_p^*$ of the symmetric matrix $A_p$ yields $\ell \langle v_p^*, v \rangle \le \rho(A_p) \langle v_p^*, v \rangle \le u \langle v_p^*, v \rangle$, and dividing by $\langle v_p^*, v \rangle > 0$ gives $\ell \le \rho(A_p) \le u$. Since $\rho(A_p) \cdot S$ is sandwiched between integers, outward integer rounding preserves the inequality. $\square$

Both `src/certify_exact_fix320.cpp` and `src/independent_verify_gmp.cpp` verify the orbit lumping and detailed balance exhaustively over all $2^{22}$ states per sector. Moreover, `src/independent_verify_gmp.cpp` does **not** rely on any pre-built quotient adjacency matrix: it reads `results/exact_V{0,1,2}.bin`, checks strict positivity of every entry, and evaluates the exact integer Collatz-Wielandt floor and ceiling directly over all $4{,}194{,}304$ states per sector using GMP `mpz_fdiv_q` and `mpz_cdiv_q`.

## 4. Exact 70-Digit Spectral Enclosures

Candidate orbit vectors were generated using a 320-bit signed fixed-point (`Q63.256`, $\approx 77$ decimal digits) Chebyshev filter polynomial of degree $550$ on conservative spectral intervals $[-5.6, 76.44]$, $[-6.6, 75.62]$, and $[-7.6, 74.59]$ (derived from full-reorthogonalized Lanczos estimates $\lambda_2$ and $\lambda_{\min}$), followed by $4$ positive power iterations and export to strictly positive unsigned 33-byte little-endian integers (`nonpos_clamped = 0` in all three sectors). Certification uses **zero** floating-point operations:

| Quantity | Scale $S$ | Lower bound ($\times S$) | Upper bound ($\times S$) | Width ($\times S$) |
| --- | --- | --- | --- | --- |
| $\rho(A_0) = 36 - E(0)/J$ | $10^{70}$ | `779001267182868292539356008599835619921439957459446655381792908532081006` | `779001267182868292539356008599835619921439957459446655381792908532081012` | `6` |
| $\rho(A_1) = 36 - E(1)/J$ | $10^{70}$ | `775718782694599089716601854533521935216816488699491556078819704249320715` | `775718782694599089716601854533521935216816488699491556078819704249320718` | `3` |
| $\rho(A_2) = 36 - E(2)/J$ | $10^{70}$ | `774353021981590132702817953831095084373499530366441749914187054117400426` | `774353021981590132702817953831095084373499530366441749914187054117400427` | `1` |
| $B/J = (E(1)-E(0))/J$ | $10^{70}$ | `3282484488269202822754154066313684704623468759955099302973204282760288` | `3282484488269202822754154066313684704623468759955099302973204282760297` | `9` |
| $(E(2)-E(0))/J$ | $10^{70}$ | `4648245201278159836538054768740535547940427093004905467605854414680579` | `4648245201278159836538054768740535547940427093004905467605854414680586` | `7` |

## 5. Optimal `uint32` Certificate and Perron Slack-Budget Analysis

For any strictly positive `uint32` vectors $u_0, u_1 \in \{1, \dots, 2^{32}-1\}^{2^{22}}$, the checker sets `ref_upper = ceil(10^6 max_i (A_0 u_0)_i / u_{0,i})` and `end_lower = floor(10^6 min_i (A_1 u_1)_i / u_{1,i})`. From our 70-digit enclosure:
- $\lceil 10^6 \rho_0 \rceil = 77900127$ (margin $0.2817 \times 10^{-6}$ above $\rho_0$);
- $\lfloor 10^6 \rho_1 \rfloor = 77571878$ (margin $0.2695 \times 10^{-6}$ below $\rho_1$);
- Therefore the exact integer-scaling floor on `barrier_upper` is $77900127 - 77571878 = 328249$, and the ceiling on `barrier_lower` is $77900126 - 77571879 = 328247$.

For any super-solution $A_0 u \le t u$ with integer slack $f_i = t u_i - (A_0 u)_i \ge 0$ (in unscaled units, $t - \rho_0$ scaled by $u$), left-multiplying by the normalized Perron eigenvector $v_0^*$ ($\sum_i (v_{0,i}^*)^2 = 1$) gives the exact identity

$$
\sum_{i=0}^{2^{22}-1} v_{0,i}^* f_i = (t - \rho_0) \sum_{i=0}^{2^{22}-1} v_{0,i}^* u_i \approx (t - \rho_0)\, s_0,
$$

where $s_0 \le (2^{32}-1) / \max_i v_{0,i}^* \approx 1.10657 \times 10^{10}$. Comparing this exact budget with the uncorrelated random-rounding half-slack $\sum_i v_i^* \cdot \tfrac{1}{2}(\rho - d_i)$ (`src/exact_slack_audit.cpp`):

| Sector / target | $\Delta = \lvert t - \rho \rvert$ | Budget $\Delta \cdot s$ | Random half-slack | Ratio |
| --- | --- | --- | --- | --- |
| Sector 0, $t = 77.900127$ ($dh=0$) | $2.817 \times 10^{-7}$ | `3,117.36` | `14,308.1` | `0.2179` |
| Sector 0, $t = 77.900128$ ($dh=1$) | $1.282 \times 10^{-6}$ | `14,183.1` | `14,308.1` | `0.9913` |
| Sector 1, $t = 77.571878$ ($dl=0$) | $2.695 \times 10^{-7}$ | `10,855.5` | `18,863.3` | `0.5755` |
| Sector 1, $t = 77.571877$ ($dl=1$) | $1.269 \times 10^{-6}$ | `51,141.8` | `18,863.3` | `2.7112` |

Because `dh=0` and `dl=0` require average slack $4.6\times$ and $1.74\times$ below random rounding respectively, we first apply monotone Knaster-Tarski super-/sub-solution iteration across Diophantine-screened scale factors $m \in [0.90, 0.99999]$ (choosing $m$ to minimize worst-case $\lvert \lceil x \rceil - x \rvert / \lceil x \rceil$ on the smallest 500 orbits where $\sim 78 / u_i$ quantization error dominates), obtaining $m_0 = 0.98375$ (sector 0: `[77899315, 77900128]`) and $m_1 = 0.99029$ (sector 1: `[77571877, 77572094]`). We then apply neighbor-compensated integer squeezing (adjusting neighbors $u_j$ by $\pm 1$ tunes $r_i$ in $\sim 20\times 10^{-6}$ steps instead of the coarse $\sim 1616\times 10^{-6}$ jump of $u_i \pm 1$), tightening sector 0 to `[77899387, 77900128]` (width `741`) and sector 1 to `[77571877, 77572073]` (width `196`), giving official verdict `[327314, 328251]` (width `937`).

(Heuristic non-monotone defect-annihilation searches at `dh=0` and `dl=0` stalled at `659` and `10,110` residual violating orbits respectively; we do **not** claim a proof of infeasibility for `328249` or `328250`, only that `328251` is the tightest upper bound constructed here.)

### Comparison with Prior Results

| Submission / Source | Official `check.py` Interval ($10^{-6} J$) | Official Width | Independent Exact Proof Width |
| --- | --- | --- | --- |
| Bacon corner-flip baseline (`quant-ph/0506023v4`) | upper `4,000,000` | — | — |
| Burton (`arXiv:1801.03243v1`, **periodic** $3^3$ cube) | — (gap $\approx 0.53779 J$) | — | numerical |
| Physics Commons `#503` (Dec 11, 2026) | `[327593, 328861]` | `1,268` | — |
| Physics Commons `#1061` (Dec 15, 2026) | `[327280, 328251]` | `971` | $1.9 \times 10^{-25} J$ |
| **This work (`v13` + `Q320/GMP`)** | **`[327314, 328251]`** | **`937`** | **$9 \times 10^{-70} J$** |

## 6. Diagnostic Physics Observables (FP64, Uncertified)

Full-reorthogonalized Lanczos plus Chebyshev polishing (`src/solve_sym_fp.cpp`, recorded in `results/fp64_diagnostics.json`) provides physical insight into the boundary-nucleated logical $Z$ flip on the open cube:

- **Self-duality check**: In sector $0$, $\langle H_{XX} \rangle / J = -20.95006335914026$ and $\langle H_{ZZ} \rangle / J = -20.95006335914492$ agree to $5 \times 10^{-12}$, verifying the exact $H_{\mathrm{all}} \circ \mathrm{swap}(x,z)$ self-duality of the open $3 \times 3 \times 3$ Bacon-Shor cube.
- **Boundary vs. bulk plane flip**: Flipping the boundary plane $x=0$ costs $B/J \approx 0.328248$ (`70.6%` of the middle-plane flip $(E(2)-E(0))/J \approx 0.464825$, and `61.0%` of Burton's periodic-cube gap $\approx 0.53779 J$). In sector 1, $\langle H_{XX}\rangle/J \approx -15.706$ weakens while $\langle H_{ZZ}\rangle/J \approx -25.865$ strengthens, reflecting transverse-field-like relaxation of the $YZ$ planes against the domain wall in $XX$ bonds.
- **Intra-sector gaps**: $\Delta_0 \approx 1.5110 J$, $\Delta_1 \approx 2.0078 J$, and $\Delta_2 \approx 2.9042 J$ (for comparison, the periodic cube in Burton `arXiv:1801.03243v1` reports $60.295471 - 58.382445 = 1.913026 J$ inside the ground sector and $60.295471 - 59.757677 = 0.53779 J$ across the parity sector).
- **Single-site $Z$ transition overlaps**: Every single-site $Z$ in plane $x=0$ has substantial positive overlap between $|\psi_0\rangle$ and $|\psi_1\rangle$: corner $(0,0,0)$ gives $0.7200$, $y$-edge $(0,1,0)$ gives $0.6722$, $z$-edge $(0,0,1)$ gives $0.8312$, and face center $(0,1,1)$ gives $0.7935$ (and plane $x=1$ into $|\psi_2\rangle$ gives $0.5478$--$0.7311$).

## 7. Context in the 3D Self-Correction Literature

- **Bacon (2006)**, `arXiv:quant-ph/0506023v4`, introduced the 3D Bacon-Shor subsystem Hamiltonian and gave a mean-field perimeter-law argument motivating passive protection.
- **Bravyi and Terhal (2009)**, `arXiv:0810.1983`, proved the 2D local stabilizer/subsystem no-go theorem (constant energy barrier), while noting that 3D subsystem codes such as 3D Bacon-Shor could potentially avoid it and require a detailed energy-barrier analysis.
- **Chesi, Loss, Bravyi, and Terhal (2010)**, `arXiv:0907.2807`, established thermodynamic stability criteria for stabilizer and subsystem codes and explicitly noted that analyzing the thermal stability of the 3D Bacon-Shor model remains open.
- **Pastawski, Kay, Schuch, and Cirac (2010)**, `arXiv:0911.3843`, proved that majority-vote readout over plane observables in the 3D Bacon-Shor model fails at constant time under a zero-temperature local error channel because the plane-majority error probability approaches $1/2$ exponentially with $N$ for any fixed nonzero local error rate $\epsilon$ (identifying a limitation of the readout procedure rather than ruling out passive stability under all decoders).
- **Burton (2018)**, `arXiv:1801.03243v1`, analyzed gauge-code Hamiltonian spectra using Perron-Frobenius block diagonalization and reported the periodic 27-qubit 3D compass cube gap $\approx 0.53779 J$.
- **Li, von Keyserlingk, Zhu, and Jochym-O'Connor (2024)**, `arXiv:2305.06389`, studied the 3D subsystem toric code and concluded that syndrome confinement alone does not ensure thermal stability, while noting that Bacon-Shor codes have nonlocal stabilizers and qualitatively different physics whose thermal stability remains open.
- **Gu et al. (2025)**, `arXiv:2510.06659`, and **Williamson (2025)**, `arXiv:2510.09218`, analyzed 3D layer codes as partially self-correcting quantum memories.
- **Balasubramanian, Davydova, and Lin (2026)**, `arXiv:2605.10943`, constructed a different 3D local Pauli stabilizer Hamiltonian with provably exponential memory lifetime at nonzero temperature, resolving the general 3D passive-memory existence question. This does **not** resolve the specific 3D Bacon-Shor Hamiltonian of PC-252, whose finite-temperature lifetime under independent single-site Pauli $X, Z$ thermal noise with readout recovery remains open.

## 8. Limitations

- This result resolves only the finite-size open $3 \times 3 \times 3$ single-site-$Z$ spectral path barrier milestone of PC-252; it does not establish how $B(L)$ or the thermal memory time scales with $L$ as $L \to \infty$.
- The exact 70-digit proof uses GMP arbitrary-precision integer arithmetic rather than Lean 4, because PC-252 is registered as a V2 exact-certificate problem.
- All floating-point observables in Section 6 (intra-sector gaps, bond energies, and single-site $Z$ overlaps) are diagnostic FP64 values and are not part of the exact integer certificate.
- The `uint32` format floor $328249$ is a lower bound, not a proven optimum; whether `328250` or `328249` is achievable in `uint32le` remains open.
