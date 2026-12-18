#!/usr/bin/env python3
"""Generate two fresh p=3 runs, check them, and retain reproducibility evidence."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin-dir", type=Path, required=True)
    parser.add_argument("--output-parent", type=Path, required=True)
    args = parser.parse_args()
    binaries = args.bin_dir.resolve()
    args.output_parent.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix="bp3-t16-s4-", dir=args.output_parent.resolve()))
    print(f"Fresh baseline data: {root}", flush=True)
    env = {**os.environ, "OMP_NUM_THREADS": "1", "UBSAN_OPTIONS": "halt_on_error=1"}

    def run(tool, arguments, directory, success=True, label=None):
        command = [str(binaries/tool), *map(str, arguments)]
        result = subprocess.run(command, cwd=directory, env=env, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
        (directory/f"{label or tool}.log").write_text(result.stdout)
        require((result.returncode == 0) == success,
                f"Unexpected exit {result.returncode}: {command}\n{result.stdout[-6000:]}")
        require(result.returncode in (0,1,2), f"Process crashed: {command}")
        require("runtime error:" not in result.stdout and "ERROR: AddressSanitizer" not in result.stdout,
                f"Sanitizer failure: {command}\n{result.stdout[-6000:]}")
        return result.stdout

    invalid = root/"invalid-inputs"
    invalid.mkdir()
    for tool in ("mr_st", "BPtab", "mr_BP"):
        run(tool, [], invalid, False, f"{tool}-no-args")
        for value in ("garbage", "-1", "512", "4junk"):
            run(tool, [value] + ([] if tool == "BPtab" else [4]), invalid, False, f"{tool}-{value}")
    run("mr_BP", [16,4], invalid, False, "mr_BP-missing-inputs")
    run("mr_BP", [16,4,"--unknown"], invalid, False, "mr_BP-unknown-option")
    run("mr_BP", [16,40], invalid, False, "mr_BP-exhausted-precision")
    require(not list(invalid.glob("16_*")), "missing-input run created computation data")

    hashes = []
    checks = []
    for number in (1,2):
        directory = root/f"run-{number}"
        directory.mkdir()
        for tool, arguments in (("mr_st", [16,5]), ("BPtab", [16]), ("mr_BP", [16,4])):
            output = run(tool, arguments, directory)
            require("p=3" in output and "p=2" not in output, f"wrong prime in {tool}")
        check = run("bp_baseline_test", [16,4], directory)
        checks.append(check.strip().splitlines()[-1])
        require("bp_baseline_test: PASS" in check, "native BP check did not pass")
        for suffix in ("BPgens", "BPres", "BPcpx", "BPAANSS_table.txt", "BPBocSS_table.txt"):
            require((directory/f"16_{suffix}").stat().st_size > 0, f"empty {suffix}")
        # Internal degree 4, cohomological filtration 1 means stem 3 in both files.
        aan = (directory/"16_BPAANSS_table.txt").read_text().splitlines()
        boc = (directory/"16_BPBocSS_table.txt").read_text().splitlines()
        require(any(line.startswith("[1-0]\t") and "deg=(3,1)" in line for line in aan), "AANSS alpha1 degree mismatch")
        require(any(line.startswith("[1-0]\t") and "deg=3" in line for line in boc), "Bockstein alpha1 degree mismatch")
        require(not (directory/"16_BPAANSS_h0.txt").exists(), "legacy product pass ran by default")
        hashes.append({p.name: sha256(p) for p in sorted(directory.iterdir()) if p.is_file() and p.suffix != ".log"})
    require(hashes[0] == hashes[1], "two fresh runs produced different data")

    # The zero-degree boundary is valid and must not index an empty chart array.
    zero = root/"degree-zero"
    zero.mkdir()
    run("mr_st", [0,3], zero)
    run("BPtab", [0], zero)
    run("mr_BP", [0,2], zero)

    # Too short a BP/I model must be rejected before entering modeled elimination.
    short = root/"short-model"
    short.mkdir()
    run("mr_st", [4,0], short)
    run("BPtab", [4], short)
    result = run("mr_BP", [4,2], short, False)
    require("mr_st must be run" in result, "short model was not diagnosed")

    source_root = Path(__file__).resolve().parents[1]
    sources = list(source_root.glob("*.cpp")) + list(source_root.glob("*.h"))
    for directory in ("algebra", "polynomial", "modules", "matrices", "matrices_mem", "hopf_algebroid", "tests"):
        sources += [p for p in (source_root/directory).glob("*") if p.suffix in (".h", ".cpp", ".py")]
    sources.append(source_root/"CMakeLists.txt")
    manifest = {
        "status": "arithmetic, build and bounded modular chain checks only. Yoneda products have separate tests.",
        "prime": 3, "coefficient_modulus": 3**40, "coefficient_digits": 40,
        "internal_t_max": 16, "cohomological_s_max": 4, "model_length": 5,
        "degree_convention": "full t; stem=t-s; AANSS plotted ordinate=s+I-filtration",
        "exponent_bits": 32, "byte_order": sys.byteorder, "omp_num_threads": 1,
        "chain_checks": checks, "data_sha256": hashes[0],
        "binary_sha256": {name: sha256(binaries/name) for name in ("mr_st", "BPtab", "mr_BP", "bp_baseline_test")},
        "source_sha256": {str(p.relative_to(source_root)): sha256(p) for p in sorted(sources)},
        "cmake_cache": str(binaries/"CMakeCache.txt"),
        "cmake_cache_sha256": sha256(binaries/"CMakeCache.txt"),
    }
    (root/"manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"PASS: two fresh runs agree on {len(hashes[0])} data files; {checks[0]}")
    print(f"Evidence: {root/'manifest.json'}")


if __name__ == "__main__":
    main()
