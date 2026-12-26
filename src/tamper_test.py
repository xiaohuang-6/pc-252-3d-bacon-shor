#!/usr/bin/env python3
"""16/16 adversarial tamper test suite against the official PC-252 checker."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

CHECKER = Path(sys.argv[1]).resolve()
GOOD_SUB = Path(sys.argv[2]).resolve()
VEC_BYTES = 2 * 4 * (1 << 22)


def run_checker(sub_dir: Path) -> dict:
    p = subprocess.run(
        [sys.executable, "-I", str(CHECKER), str(sub_dir)],
        capture_output=True, text=True, timeout=60,
    )
    assert p.returncode == 0, f"checker exit {p.returncode}: {p.stderr}"
    lines = [ln.strip() for ln in p.stdout.splitlines() if ln.strip().startswith("{")]
    assert lines, f"no JSON verdict: {p.stdout}"
    return json.loads(lines[-1])


def make_case(tmp: Path, name: str, cert_text: str, vec_mode: str = "link") -> Path:
    d = tmp / name
    d.mkdir()
    (d / "certificate.json").write_text(cert_text)
    src = GOOD_SUB / "vectors.u32le"
    dst = d / "vectors.u32le"
    if vec_mode == "link":
        os.link(src, dst)
    elif vec_mode == "none":
        pass
    elif vec_mode == "trunc":
        with open(src, "rb") as rf, open(dst, "wb") as wf:
            wf.write(rf.read(VEC_BYTES - 1))
    elif vec_mode == "extend":
        shutil.copy2(src, dst)
        with open(dst, "ab") as wf:
            wf.write(b"\x01")
    elif vec_mode == "zero_s0":
        shutil.copy2(src, dst)
        with open(dst, "r+b") as wf:
            wf.seek(0)
            wf.write(b"\x00\x00\x00\x00")
    elif vec_mode == "zero_s1":
        shutil.copy2(src, dst)
        with open(dst, "r+b") as wf:
            wf.seek(VEC_BYTES // 2)
            wf.write(b"\x00\x00\x00\x00")
    elif vec_mode == "symlink":
        os.symlink(src, dst)
    return d


def main():
    good_cert = json.dumps({"method": "sector_vectors", "path": [0, 1, 3, 7]})
    baseline = run_checker(GOOD_SUB)
    assert baseline.get("valid") is True, f"baseline invalid: {baseline}"
    print("BASELINE:", json.dumps(baseline))

    tests = [
        ("01_missing_vectors", good_cert, "none"),
        ("02_truncated_vectors", good_cert, "trunc"),
        ("03_extended_vectors", good_cert, "extend"),
        ("04_zero_entry_sector0", good_cert, "zero_s0"),
        ("05_zero_entry_sector1", good_cert, "zero_s1"),
        ("06_symlink_vectors", good_cert, "symlink"),
        ("07_extra_json_key", '{"method":"sector_vectors","path":[0,1,3,7],"score":1}', "link"),
        ("08_duplicate_json_key", '{"method":"sector_vectors","method":"operator_norm","path":[0,1,3,7]}', "link"),
        ("09_bool_mask", '{"method":"sector_vectors","path":[0,true,3,7]}', "link"),
        ("10_float_mask", '{"method":"sector_vectors","path":[0,1.0,3,7]}', "link"),
        ("11_out_of_range_mask", '{"method":"sector_vectors","path":[0,1,3,8]}', "link"),
        ("12_two_site_jump", '{"method":"sector_vectors","path":[0,3,7]}', "link"),
        ("13_wrong_endpoint", '{"method":"sector_vectors","path":[0,1,3]}', "link"),
        ("14_unknown_method", '{"method":"spectral_exact","path":[0,1,3,7]}', "link"),
        ("15_nonfinite_constant", '{"method":"sector_vectors","path":[0,NaN,3,7]}', "link"),
        ("16_giant_integer", '{"method":"sector_vectors","path":[0,1234567890123456,3,7]}', "link"),
    ]
    passed = 0
    results = []
    with tempfile.TemporaryDirectory(prefix="pc252-tamper-", dir=str(GOOD_SUB.parent)) as td:
        tmp = Path(td)
        for name, cert, mode in tests:
            d = make_case(tmp, name, cert, mode)
            v = run_checker(d)
            ok = (v.get("valid") is False)
            passed += int(ok)
            results.append({"test": name, "rejected": ok, "message": v.get("message")})
            print(f"  [{ 'PASS' if ok else 'FAIL' }] {name}: valid={v.get('valid')} msg={v.get('message')}")
        # Bonus soundness test: swapped sector payloads cannot produce a false improvement
        sw = tmp / "bonus_swapped_sectors"
        sw.mkdir()
        (sw / "certificate.json").write_text(good_cert)
        with open(GOOD_SUB / "vectors.u32le", "rb") as rf, open(sw / "vectors.u32le", "wb") as wf:
            a = rf.read(VEC_BYTES // 2); b = rf.read(VEC_BYTES // 2)
            wf.write(b); wf.write(a)
        vs = run_checker(sw)
        print(f"  [SOUNDNESS] bonus_swapped_sectors: valid={vs.get('valid')} improves={vs.get('improves_record')} lo={vs.get('barrier_lower')} hi={vs.get('barrier_upper')}")
        assert vs.get("improves_record") is False and vs.get("barrier_lower") <= 328249 <= vs.get("barrier_upper")
    print(f"TAMPER SUMMARY: {passed}/{len(tests)} rejected")
    if passed != len(tests):
        sys.exit(1)
    # Also write JSON summary if 3rd arg provided
    if len(sys.argv) >= 4:
        Path(sys.argv[3]).write_text(json.dumps({
            "baseline": baseline,
            "passed": passed,
            "total": len(tests),
            "cases": results,
        }, indent=2) + "\n")


if __name__ == "__main__":
    main()
