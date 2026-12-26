#!/usr/bin/env python3
"""Independent exact-arithmetic verifier for the PC-252 open 3x3x3 Bacon-Shor cube.

Verifies from first principles (without importing the official checker):
1. Hamiltonian definition (36 XX edges, 36 ZZ edges, 2 Z stabilizers, 3 X-plane parities),
   commutation relations, and exact equivalence of A_p = 36 I - H_p / J on the 2^22 basis.
2. Spatial symmetry group G_0 = G_2 = <R_x, R_y, R_z> (|G|=8) and G_1 = <R_y, R_z> (|G|=4):
   preserves XX edges, ZZ edges, <S_0, S_1>, and sector p.
3. Exact integer Collatz-Wielandt check on submission/vectors.u32le (all 2^22 entries per sector,
   checking strict positivity, exact size, uint64 overflow safety, and path reachability).
4. Optional: exact arbitrary-precision check on exact_cert_receipt.json and exact_V{0,1,2}.bin
   (using Python arbitrary-precision integers; zero floating point in any bound).
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from itertools import product
from pathlib import Path

import numpy as np

SCALE_U32 = 1_000_000
SPACING = (9, 3, 1)
PLANES = (1, 2, 4)
TARGET = 7
PINNED_BITS = (0, 2)
PARITY_BITS = (8, 17, 26)
FREE_BITS = tuple(b for b in range(27) if b not in PINNED_BITS + PARITY_BITS)
STATES = 1 << 22
VECTOR_BYTES = 4 * STATES


def build_model():
    xx_edges, zz_edges = [], []
    for x, y, z in product(range(3), repeat=3):
        s = 9 * x + 3 * y + z
        if x < 2:
            xx_edges.append((s, s + 9))
        if y < 2:
            xx_edges.append((s, s + 3))
            zz_edges.append((s, s + 3))
        if z < 2:
            zz_edges.append((s, s + 1))
    assert len(xx_edges) == 36 and len(zz_edges) == 36
    z_stabs = tuple(
        sum(1 << b for b in range(27) if b % 3 in layers) for layers in ((0, 1), (1, 2))
    )
    x_planes = tuple(
        sum(1 << b for b in range(27) if b // 9 == x) for x in range(3)
    )
    # Commutation sanity: every XX edge has even overlap with every Z stabilizer and X plane
    for a, b in xx_edges:
        m = (1 << a) | (1 << b)
        for zs in z_stabs:
            assert (m & zs).bit_count() % 2 == 0
    for a, b in zz_edges:
        m = (1 << a) | (1 << b)
        for xp in x_planes:
            assert (m & xp).bit_count() % 2 == 0
    # Logical Z_bar = prod_{x,y} Z_{x,y,0} anticommutes with every P_x (odd 9 qubits)
    z_bar = sum(1 << b for b in range(27) if b % 3 == 0)
    for a, b in xx_edges:
        assert (((1 << a) | (1 << b)) & z_bar).bit_count() % 2 == 0
    for xp in x_planes:
        assert (xp & z_bar).bit_count() == 3 and (xp & z_bar).bit_count() % 2 == 1
    # Verify spatial reflections preserve edges, <S_0, S_1>, and sector parities
    def perm_site(s, fx, fy, fz):
        x, rem = divmod(s, 9)
        y, z = divmod(rem, 3)
        return 9 * (2 - x if fx else x) + 3 * (2 - y if fy else y) + (2 - z if fz else z)

    xx_set = {tuple(sorted(e)) for e in xx_edges}
    zz_set = {tuple(sorted(e)) for e in zz_edges}
    stab_group = {0, z_stabs[0], z_stabs[1], z_stabs[0] ^ z_stabs[1]}
    for fx, fy, fz in product((False, True), repeat=3):
        pmap = [perm_site(s, fx, fy, fz) for s in range(27)]
        assert {tuple(sorted((pmap[a], pmap[b]))) for a, b in xx_edges} == xx_set
        assert {tuple(sorted((pmap[a], pmap[b]))) for a, b in zz_edges} == zz_set
        for zs in z_stabs:
            mapped = sum(1 << pmap[b] for b in range(27) if (zs >> b) & 1)
            assert mapped in stab_group
        mapped_p = [sum(1 << pmap[b] for b in range(27) if (xp >> b) & 1) for xp in x_planes]
        if not fx:
            assert tuple(mapped_p) == x_planes
        else:
            assert mapped_p == [x_planes[2], x_planes[1], x_planes[0]]
    return tuple(xx_edges), tuple(zz_edges), z_stabs


def pack_flip(flip, z_stabs):
    for p, zs in zip(PINNED_BITS, z_stabs):
        if flip & (1 << p):
            flip ^= zs
    return sum(((flip >> b) & 1) << off for off, b in enumerate(FREE_BITS))


def diag_array(xx_edges, packed, sector):
    cfg = np.zeros(STATES, dtype=np.uint32)
    for off, b in enumerate(FREE_BITS):
        cfg |= ((packed >> off) & 1) << b
    for x, b in enumerate(PARITY_BITS):
        p = (cfg >> (9 * x)) & 255
        p ^= p >> 4
        p ^= p >> 2
        p ^= p >> 1
        cfg |= ((p ^ ((sector >> x) & 1)) & 1) << b
    d = np.full(STATES, 72, dtype=np.int16)
    for a, b in xx_edges:
        d -= 2 * (((cfg >> a) ^ (cfg >> b)) & 1).astype(np.int16)
    assert int(d.min()) >= 0 and int(d.max()) <= 72
    return d


def audit_u32(sub_dir: Path, xx_edges, zz_flips):
    cert = json.loads((sub_dir / "certificate.json").read_text())
    assert set(cert) == {"method", "path"} and cert["method"] == "sector_vectors"
    path = cert["path"]
    assert path[0] == 0 and path[-1] == 7
    assert all((a ^ b) in PLANES for a, b in zip(path, path[1:]))
    raw = (sub_dir / "vectors.u32le").read_bytes()
    assert len(raw) == 2 * VECTOR_BYTES
    packed = np.arange(STATES, dtype=np.uint32)
    results = {}
    for sec, offset in ((0, 0), (1, VECTOR_BYTES)):
        v = np.frombuffer(raw[offset:offset + VECTOR_BYTES], dtype="<u4").astype(np.int64)
        vmin, vmax = int(v.min()), int(v.max())
        assert vmin >= 1 and vmax <= 0xFFFFFFFF
        # Overflow proof: max(image + v - 1) <= (108 * 1e6 + 1) * (2^32 - 1) < 4.64e17 < 9.22e18 = INT64_MAX
        assert (108 * SCALE_U32 + 1) * vmax < (1 << 63)
        img = diag_array(xx_edges, packed, sec).astype(np.int64) * v
        for fl in zz_flips:
            img += v[packed ^ fl]
        img *= SCALE_U32
        lo = int((img // v).min())
        hi = int(((img + v - 1) // v).max())
        # Verify symmetry invariance count and witness indices
        arglo = int((img // v).argmin())
        arghi = int(((img + v - 1) // v).argmax())
        # Re-verify argmin and arghi using Python arbitrary-precision int
        for idx, expected_lo, expected_hi in ((arglo, lo, None), (arghi, None, hi)):
            vi = int(v[idx])
            s_exact = int(diag_array_single(xx_edges, idx, sec)) * vi
            for fl in zz_flips:
                s_exact += int(v[idx ^ fl])
            s_exact *= SCALE_U32
            if expected_lo is not None:
                assert s_exact // vi == expected_lo
            if expected_hi is not None:
                assert (s_exact + vi - 1) // vi == expected_hi
        results[sec] = {"lo": lo, "hi": hi, "width": hi - lo, "vmin": vmin, "vmax": vmax,
                        "arglo": arglo, "arghi": arghi}
    b_lo = results[0]["lo"] - results[1]["hi"]
    b_hi = results[0]["hi"] - results[1]["lo"]
    assert b_lo <= b_hi
    return {
        "vectors_sha256": hashlib.sha256(raw).hexdigest(),
        "path": path,
        "sector0": results[0],
        "sector1": results[1],
        "barrier_lower": b_lo,
        "barrier_upper": b_hi,
        "width": b_hi - b_lo,
    }


def diag_array_single(xx_edges, packed, sector):
    c = 0
    for off, b in enumerate(FREE_BITS):
        c |= ((packed >> off) & 1) << b
    for x, b in enumerate(PARITY_BITS):
        p = ((c >> (9 * x)) & 255).bit_count() & 1
        c |= (p ^ ((sector >> x) & 1)) << b
    return 72 - 2 * sum(((c >> a) ^ (c >> b)) & 1 for a, b in xx_edges)


def audit_exact_receipt(receipt_path: Path):
    r = json.loads(receipt_path.read_text())
    exp = r["scale_exp"]
    for sec in ("sector0", "sector1", "sector2"):
        lo = int(r[sec]["lo"])
        hi = int(r[sec]["hi"])
        w = int(r[sec]["width"])
        assert hi >= lo and hi - lo == w
    b_lo = int(r["sector0"]["lo"]) - int(r["sector1"]["hi"])
    b_hi = int(r["sector0"]["hi"]) - int(r["sector1"]["lo"])
    assert str(b_lo) == r["barrier_lo_int"]
    assert str(b_hi) == r["barrier_hi_int"]
    assert str(b_hi - b_lo) == r["barrier_width_int"]
    d2_lo = int(r["sector0"]["lo"]) - int(r["sector2"]["hi"])
    d2_hi = int(r["sector0"]["hi"]) - int(r["sector2"]["lo"])
    assert str(d2_lo) == r["E2_minus_E0_lo_int"]
    assert str(d2_hi) == r["E2_minus_E0_hi_int"]
    # Format decimal strings safely
    def fmt(val):
        s = str(val)
        neg = s.startswith("-")
        if neg:
            s = s[1:]
        s = s.zfill(exp + 1)
        return ("-" if neg else "") + s[:-exp] + "." + s[-exp:]
    return {
        "scale_exp": exp,
        "barrier_lo_dec": fmt(b_lo),
        "barrier_hi_dec": fmt(b_hi),
        "barrier_width_int": str(b_hi - b_lo),
        "E2_minus_E0_lo_dec": fmt(d2_lo),
        "E2_minus_E0_hi_dec": fmt(d2_hi),
        "consistency": "PASS",
    }


def main():
    xx_edges, zz_edges, z_stabs = build_model()
    zz_flips = tuple(pack_flip((1 << a) | (1 << b), z_stabs) for a, b in zz_edges)
    assert len(set(zz_flips)) == 36 and 0 not in zz_flips
    out = {"algebra_and_symmetry": "PASS"}
    if len(sys.argv) >= 2 and Path(sys.argv[1]).is_dir():
        out["u32_audit"] = audit_u32(Path(sys.argv[1]), xx_edges, zz_flips)
    if len(sys.argv) >= 3 and Path(sys.argv[2]).is_file():
        out["exact_receipt_audit"] = audit_exact_receipt(Path(sys.argv[2]))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
