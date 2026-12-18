#!/usr/bin/env python3
"""Generate and inspect a fresh bounded p=3 sphere resolution and readable run bundle.

Example:
  python3 scripts/run_bp3_range.py --bin-dir build-p3/bp3-baseline \\
    --output-dir output/bp3-runs/t16-s2-c2 --max-degree 16 --max-s 2 \\
    --bockstein-cutoff 2
"""

import argparse
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import sys
import time

from bp3_run_reports import render_reports, report_source_hashes, sha256
from view_bp3_run import open_chart


TOOLS = ("mr_st", "BPtab", "mr_BP", "bp3_inspect")


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--bin-dir", type=Path, required=True, help="CMake build folder containing the four p=3 executables")
    parser.add_argument("--output-dir", type=Path, required=True, help="fresh or empty run folder; existing data are never overwritten")
    parser.add_argument("--max-degree", type=int, default=16, help="maximum full internal BP degree t (default: 16)")
    parser.add_argument("--max-s", type=int, default=2, help="maximum displayed cohomological degree s (default: 2)")
    parser.add_argument("--resolution-length", type=int, help="stored BP length L; default max(2,max-s+1) includes the next outgoing map")
    parser.add_argument("--bockstein-cutoff", type=int, help="constant per-map valuation cutoff, independent of resolution length; default legacy L-s-1")
    parser.add_argument("--known-digits", type=int, default=40, help="verification precision N in 1..40; storage remains modulo 3^40")
    parser.add_argument("--timeout", type=float, default=120, help="timeout in seconds for each native command (default: 120)")
    parser.add_argument("--open-browser", choices=("chrome", "default", "none"), default="none",
                        help="optionally open the finished chart in Chrome or the default browser")
    return parser


def resolve_config(args):
    length = args.resolution_length if args.resolution_length is not None else max(2,args.max_s+1)
    if not 0 <= args.max_degree <= 511:
        raise ValueError("--max-degree must be in 0..511 (full internal degree t)")
    if not 0 <= args.max_s <= 39:
        raise ValueError("--max-s must be in 0..39")
    if not 2 <= length <= 39:
        raise ValueError("--resolution-length must be in 2..39; choose --max-s <= 38 for the default outgoing-map context")
    if args.max_s > length:
        raise ValueError("--max-s cannot exceed --resolution-length")
    if not 1 <= args.known_digits <= 40:
        raise ValueError("--known-digits must be in 1..40")
    if args.bockstein_cutoff is not None and not 0 <= args.bockstein_cutoff < args.known_digits:
        raise ValueError("--bockstein-cutoff must be nonnegative and strictly smaller than --known-digits")
    if args.bockstein_cutoff is None and length-1 >= args.known_digits:
        raise ValueError("legacy cutoff L-1 reaches the verification precision; set a smaller --bockstein-cutoff")
    if not math.isfinite(args.timeout) or not args.timeout > 0:
        raise ValueError("--timeout must be a finite positive number")
    return {
        "max_internal_degree": args.max_degree,
        "report_s_max": args.max_s,
        "resolution_length": length,
        "model_length": length+1,
        "known_digits": args.known_digits,
        "bockstein_cutoff_mode": "constant" if args.bockstein_cutoff is not None else "legacy",
        "bockstein_cutoffs": [args.bockstein_cutoff if args.bockstein_cutoff is not None else length-s-1 for s in range(length)],
    }


def source_hashes(root):
    paths = list(root.glob("*.cpp")) + list(root.glob("*.h")) + [root/"CMakeLists.txt"]
    for directory in ("algebra", "polynomial", "modules", "matrices", "matrices_mem", "hopf_algebroid", "tests", "scripts"):
        paths += [p for p in (root/directory).glob("*") if p.suffix in (".cpp", ".h", ".py")]
    return {str(p.relative_to(root)):sha256(p) for p in sorted(set(paths)) if p.is_file()}


def finish_reports(output, manifest):
    reports = output/"reports"
    source = reports/"complex.json"
    sources = report_source_hashes()
    digest = sha256(source)
    bounds, checks, counts, summary = render_reports(source, reports, digest, include_text=True)
    manifest.update(inspection_bounds=bounds, verification=checks,
                    displayed_basis_status_counts=dict(counts), additive_e2=summary,
                    chart_source_sha256=sources)
    manifest["data_sha256"] = {
        str(path.relative_to(output)): (digest if path == source else sha256(path))
        for directory in (output/"raw", reports) for path in sorted(directory.iterdir()) if path.is_file()
    }
    manifest["status"] = "passed_bounded_modular_checks"
    return counts, summary


def run_range(args):
    config = resolve_config(args)
    binaries = args.bin_dir.resolve()
    for name in TOOLS:
        path = binaries/name
        if not path.is_file() or not os.access(path,os.X_OK):
            build = shlex.quote(str(args.bin_dir))
            raise ValueError(f"missing executable: {path}\n"
                             f"From the repository root, run:\n"
                             f"  cmake -S . -B {build} -DCMAKE_BUILD_TYPE=Release\n"
                             f"  cmake --build {build} --target p3_bounded -j 4")
    output = args.output_dir.resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError(f"output folder must be new or empty: {output}")
    output.mkdir(parents=True,exist_ok=True)
    raw = output/"raw"; logs = output/"logs"; reports = output/"reports"
    for directory in (raw,logs,reports):
        directory.mkdir()
    manifest = {
        "schema_version": 1, "status": "running", "prime": 3,
        "scope": "bounded modular primitive-complex verification and additive ANSS E2 certification",
        "requested": {"max_degree":args.max_degree,"max_s":args.max_s,"resolution_length":args.resolution_length,
                      "bockstein_cutoff":args.bockstein_cutoff,"known_digits":args.known_digits},
        "effective_bounds": config, "storage_digits": 40, "coefficient_modulus": str(3**40),
        "legacy_generation": {"coefficient_digits":40,"bockstein_cutoffs":[config["resolution_length"]-s-1 for s in range(config["resolution_length"])],
                              "note":"mr_BP retains its legacy table files; reports/complex.json independently rebuilds inspection tables with the requested cutoff"},
        "byte_order": sys.byteorder, "omp_num_threads":1, "commands":[],
        "binary_sha256": {name:sha256(binaries/name) for name in TOOLS},
        "source_sha256": source_hashes(Path(__file__).resolve().parents[1]),
        "source_snapshot_note":"The source hashes describe the files present at run time; executable hashes identify the actual tools used.",
    }
    cache = binaries/"CMakeCache.txt"
    if cache.is_file():
        manifest["cmake_cache_sha256"] = sha256(cache)
    manifest_path = output/"manifest.json"

    def save_manifest():
        manifest_path.write_text(json.dumps(manifest,indent=2)+"\n",encoding="utf-8")

    def command(name,arguments):
        cmd = [str(binaries/name),*map(str,arguments)]
        record = {"argv":cmd,"cwd":str(raw),"log":f"logs/{name}.log"}
        manifest["commands"].append(record)
        save_manifest()
        start = time.monotonic()
        try:
            result = subprocess.run(cmd,cwd=raw,env={**os.environ,"OMP_NUM_THREADS":"1","UBSAN_OPTIONS":"halt_on_error=1"},
                                    text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=args.timeout)
            record["returncode"] = result.returncode
            (logs/f"{name}.log").write_text(result.stdout,encoding="utf-8")
            if result.returncode != 0 or "runtime error:" in result.stdout or "ERROR: AddressSanitizer" in result.stdout:
                raise RuntimeError(f"{name} failed; see {logs/(name+'.log')}\n{result.stdout[-2500:]}")
        except subprocess.TimeoutExpired as exc:
            text = exc.stdout or ""
            if isinstance(text,bytes):
                text = text.decode(errors="replace")
            (logs/f"{name}.log").write_text(text+"\nTIMEOUT\n",encoding="utf-8")
            record["timed_out"] = True
            raise RuntimeError(f"{name} exceeded {args.timeout:g}s; see {logs/(name+'.log')}") from exc
        finally:
            record["elapsed_seconds"] = round(time.monotonic()-start,3)
            save_manifest()

    save_manifest()
    print(f"Run folder: {output}",flush=True)
    try:
        t = config["max_internal_degree"]; length = config["resolution_length"]
        command("mr_st",[t,length+1])
        command("BPtab",[t])
        command("mr_BP",[t,length])
        inspect_args = [t,length,"--output",reports/"complex.json","--known-digits",args.known_digits,"--report-s-max",args.max_s]
        if args.bockstein_cutoff is not None:
            inspect_args += ["--bockstein-cutoff",args.bockstein_cutoff]
        command("bp3_inspect",inspect_args)
        counts, summary = finish_reports(output,manifest)
        save_manifest()
        print(f"PASS: primitive-complex checks modulo 3^{args.known_digits}; {sum(counts.values())} displayed basis elements.")
        print(f"Open {reports/'chart.html'}")
        print(f"Open {reports/'anss-e2.html'} ({summary['plotted_summands']} additive summands; "
              f"{summary['unresolved_bidegrees']} unresolved bidegrees)")
        print(f"Read {reports/'complex.txt'}")
        if args.open_browser != "none":
            try:
                open_chart(reports/"chart.html", args.open_browser)
                manifest["browser_open"] = {"browser":args.open_browser,"status":"launch_requested"}
            except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
                # A display-launch failure does not invalidate the computation.
                manifest["browser_open"] = {"browser":args.open_browser,"status":"failed","error":str(exc)}
                print(f"Computation passed, but the browser was not opened: {exc}",file=sys.stderr)
            save_manifest()
        return output
    except Exception as exc:
        manifest["status"] = "failed"
        manifest["error"] = str(exc)
        save_manifest()
        raise


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return run_range(args)
    except (ArithmeticError,ValueError,RuntimeError,OSError,json.JSONDecodeError) as exc:
        print(f"run_bp3_range: {exc}",file=sys.stderr)
        return 1


if __name__ == "__main__":
    result = main()
    sys.exit(result if isinstance(result,int) else 0)
