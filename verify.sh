#!/usr/bin/env sh
# Deterministic reproducible verification script for PC-252 (open 3x3x3 Bacon-Shor cube).
# Produces byte-identical stdout across repeated runs and fresh clean clones.
# Note: Does NOT bundle or depend on the external OpenRSI/Physics Commons verifier script.
set -eu

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

echo "=== PC-252 VERIFICATION ==="
echo "--- 1. Checking SHA-256 of pinned certificates ---"
sha256sum submission/certificate.json submission/vectors.u32le results/exact_cert_receipt.json results/exact_V0.bin results/exact_V1.bin results/exact_V2.bin

echo "--- 2. Independent Python algebra, symmetry, full-2^22 uint32, and 70-digit receipt audit ---"
python3 src/audit_u32_and_exact.py submission results/exact_cert_receipt.json

echo "--- 3. Independent C++ GMP exhaustive full-2^22 verification of 70-digit witnesses ---"
if command -v g++ >/dev/null 2>&1 && [ -f /usr/include/gmp.h ]; then
  BIN="$(mktemp /tmp/pc252-ind-verify.XXXXXX)"
  trap 'rm -f "$BIN"' EXIT
  g++ -O3 -std=c++17 -fopenmp src/independent_verify_gmp.cpp -lgmp -o "$BIN"
  (cd results && OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}" "$BIN" 70)
else
  echo "GMP_NOT_AVAILABLE: skipped step 3"
fi
echo "=== PC-252 VERIFICATION COMPLETE ==="
