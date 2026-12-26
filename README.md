# PC-252: 70-Digit Certified Spectral Barrier and Optimal `uint32` Enclosure on the Open 3x3x3 Bacon-Shor Cube

This repository contains a verified submission for the scoped V2 milestone of Physics Commons problem **PC-252** (*Thermal self-correction in the three-dimensional Bacon-Shor Hamiltonian*, <https://openrsi.foundation/openrsi-physics/#commons/p/PC-252>).

**Important scope note:** The thermodynamic-limit question of PC-252 (passive finite-temperature memory lifetime growing unboundedly with odd box size $L$ under independent single-site Pauli $X, Z$ noise with recovery at readout) remains **open**.

## Summary of Results

1. **Unmodified official PC-252 checker verdict (`submission/`)**:
   ```json
   {"valid": true, "level": "A", "milestone": "L3", "score": 328251, "objective": 328251, "improves_record": true, "barrier_lower": 327314, "barrier_upper": 328251, "message": "Certified enclosure of the minimum spectral path barrier"}
   ```
   - Matches `#1061` at `barrier_upper = 328251` (2 micro-units above the `SCALE = 10^6` integer-scaling floor `328249`), while strictly improving `barrier_lower` by `+34` micro-units (`327280 -> 327314`) and narrowing total official width by `-34` micro-units (`971 -> 937`).
   - Improves `#503` (`[327593, 328861]`, width `1268`) by `-610` micro-units on `score` and `-331` micro-units on width.
   - `submission/certificate.json`: `{"method":"sector_vectors","path":[0,1,3,7]}`
   - `submission/vectors.u32le`: `33,554,432` bytes, SHA-256 `7c7d4022a2335e4b5b76d447b46c8656438b38eb9699aa60fbd56aebff5a900e`

2. **Exact 70-digit GMP integer Collatz-Wielandt proof (`results/exact_V{0,1,2}.bin`, `results/exact_cert_receipt.json`)**:
   - $B/J = (E(1) - E(0))/J \in [0.3282484488269202822754154066313684704623468759955099302973204282760288,\; 0.3282484488269202822754154066313684704623468759955099302973204282760297]$ (width $9 \times 10^{-70} J$, $2.11 \times 10^{44}\times$ tighter than `#1061`'s $1.9 \times 10^{-25} J$, agreeing on all 25 prior digits).
   - Middle-plane flip $(E(2) - E(0))/J \in [0.4648245201278159836538054768740535547940427093004905467605854414680579,\; 0.4648245201278159836538054768740535547940427093004905467605854414680586]$ (width $7 \times 10^{-70} J$).
   - Independently verified with zero floating-point operations directly over all $3 \times 2^{22} = 12{,}582{,}912$ basis states by `src/independent_verify_gmp.cpp`.

3. **Exact Perron slack-budget theorem & diagnostics**: See [proof.md](proof.md) and `results/fp64_diagnostics.json`.

## Repository Layout

- `submission/certificate.json`, `submission/vectors.u32le` — direct input for the unmodified official PC-252 checker (no build or extraction needed).
- `results/check_output.txt` — verbatim stdout from the unmodified official checker.
- `results/exact_cert_receipt.json` — exact 70-digit integer intervals for sectors `0`, `1`, `2`, `B/J`, and `(E(2)-E(0))/J`.
- `results/exact_V0.bin`, `results/exact_V1.bin`, `results/exact_V2.bin` — pinned positive 33-byte-per-entry orbit witness vectors (`17.5 MB`, `34.8 MB`, `17.5 MB`) for direct zero-solver GMP verification.
- `results/fp64_diagnostics.json` — uncertified FP64 gaps, bond energies (self-duality check), single-site $Z$ overlaps, and Perron slack-budget ratios.
- `results/tamper_summary.json` — `16/16` adversarial tamper rejection suite results.
- `src/` — self-contained C++17 and Python source code (solver, optimizer, independent verifier, slack audit, and tamper suite).
- `trace/events.jsonl` — redacted, timestamped `pc-trace/1` research and verification trajectory.
- `proof.md`, `log.md`, `verify.sh`, `LICENSE`.

No OpenRSI/Physics Commons task or checker source files are redistributed in this repository.

## Reproducing Verification

```sh
sh verify.sh
```

`verify.sh` checks SHA-256 hashes, runs the independent Python first-principles algebra/symmetry/full-$2^{22}$ `uint32`/receipt verifier (`src/audit_u32_and_exact.py`), and (when `g++` and GMP headers are installed) compiles and runs `src/independent_verify_gmp.cpp` directly over all $3 \times 4{,}194{,}304$ basis states of the pinned 70-digit witness vectors.

To run the official checker externally (not bundled here):

```sh
python3 -I /path/to/official/check.py submission
```

## License

Code is licensed under **Apache-2.0** (see [LICENSE](LICENSE)). Text, proofs, and data files are licensed under **CC BY 4.0**.

## Contributor

Xiao Huang | Duke University | https://orcid.org/0000-0002-8680-7029 | xiaohuang-6 | solver
