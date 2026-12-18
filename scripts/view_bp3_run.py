#!/usr/bin/env python3
"""Refresh the primitive and additive E2 charts of a saved run, then open one.

Example:
  python3 scripts/view_bp3_run.py output/my-bp3-run --browser chrome
Use --browser none to refresh without launching a browser.
"""

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import webbrowser

from bp3_run_reports import render_reports, report_source_hashes, sha256


CHART_FILES = ("chart.html", "primitive-complex.svg", "anss-e2.html", "anss-e2.svg", "anss-e2.json")


def refresh_chart(run_dir, view="primitive"):
    """Derive reports from the checked matrices; preserve original input provenance."""
    root = Path(run_dir).resolve()
    manifest_path = root/"manifest.json"
    reports = root/"reports"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    recorded = manifest.get("data_sha256", {})
    if "reports/complex.json" not in recorded:
        raise ValueError("run manifest has no checked complex.json hash")
    names = set(CHART_FILES)
    names.update(Path(name).name for name in recorded if re.fullmatch(r"reports/chart-t\d+\.html", name))
    chart_paths = {"reports/"+name for name in names}
    # Only generated views may be refreshed; input hashes must match.
    for relative, expected in recorded.items():
        if relative in chart_paths:
            continue
        path = (root/relative).resolve()
        if root not in path.parents:
            raise ValueError("manifest data path lies outside the run folder")
        if sha256(path) != expected:
            raise ValueError(f"recorded computation data changed: {relative}; chart not refreshed")
    before = {"reports/"+name: sha256(reports/name) if (reports/name).is_file() else None
              for name in names}
    chart = reports/("anss-e2.html" if view == "e2" else "chart.html")
    sources = report_source_hashes()
    if (manifest.get("chart_source_sha256") == sources
            and all(digest and digest == recorded.get(name) for name, digest in before.items())):
        return chart, False
    with tempfile.TemporaryDirectory(prefix=".chart-refresh-", dir=reports) as temporary:
        staging = Path(temporary)
        _, _, _, summary = render_reports(reports/"complex.json", staging, recorded["reports/complex.json"])
        after = {"reports/"+path.name: sha256(path) for path in sorted(staging.iterdir())}
        changed = before != after
        for relative in after:
            (staging/Path(relative).name).replace(root/relative)
        for obsolete in before.keys() - after.keys():
            (root/obsolete).unlink(missing_ok=True)
            recorded.pop(obsolete, None)
    if changed or manifest.get("chart_source_sha256") != sources:
        manifest["chart_source_sha256"] = sources
        manifest.setdefault("chart_refreshes", []).append({
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "scope": "chart rendering and additive cohomology of checked saved matrices; no native recomputation",
            "additive_e2": summary,
            "complex_sha256": recorded["reports/complex.json"],
            "previous_chart_sha256": before,
            "new_chart_sha256": after,
            "source_sha256": sources,
        })
        manifest["data_sha256"].update(after)
        # Original source/binary hashes, checks, bounds and status remain intact.
        with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=root,
                                         prefix=".manifest-", delete=False) as stream:
            temporary_manifest = Path(stream.name)
            stream.write(json.dumps(manifest, indent=2)+"\n")
        try:
            temporary_manifest.replace(manifest_path)
        finally:
            if temporary_manifest.exists():
                temporary_manifest.unlink()
    return chart, changed


def open_chart(chart_path, browser="chrome"):
    """Explicit Chrome selection avoids the OS association for .html files."""
    if browser == "none":
        return
    path = Path(chart_path).resolve()
    if not path.is_file():
        raise ValueError(f"chart file does not exist: {path}")
    uri = path.as_uri()
    if browser == "default":
        if not webbrowser.open(uri, new=2):
            raise RuntimeError("the default browser could not be opened")
        return
    if browser != "chrome":
        raise ValueError("browser must be chrome, default, or none")
    if sys.platform == "darwin":
        command = ["open", "-a", "Google Chrome", uri]
    elif sys.platform == "win32":
        candidates = [Path(os.environ.get(key, ""))/"Google/Chrome/Application/chrome.exe"
                      for key in ("PROGRAMFILES", "PROGRAMFILES(X86)", "LOCALAPPDATA")
                      if os.environ.get(key)]
        executable = next((str(path) for path in candidates if path.is_file()), None)
        if executable is None:
            raise RuntimeError("Google Chrome was not found; open the chart manually or use --browser default")
        subprocess.Popen([executable, uri])
        return
    else:
        executable = next((shutil.which(name) for name in ("google-chrome", "google-chrome-stable", "chromium", "chromium-browser")
                           if shutil.which(name)), None)
        if executable is None:
            raise RuntimeError("Chrome/Chromium was not found; open the chart manually or use --browser default")
        subprocess.Popen([executable, uri])
        return
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            text=True, timeout=15)
    if result.returncode:
        raise RuntimeError(result.stderr.strip() or "Google Chrome could not be opened")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run_dir", type=Path, help="existing run folder containing manifest.json and reports/complex.json")
    parser.add_argument("--browser", choices=("chrome", "default", "none"), default="chrome")
    parser.add_argument("--chart", choices=("primitive", "e2"), default="primitive", help="which view to open")
    args = parser.parse_args(argv)
    try:
        chart, changed = refresh_chart(args.run_dir, args.chart)
        print(("Refreshed" if changed else "Chart is current:")+f" {chart}")
    except (ArithmeticError, OSError, ValueError, KeyError, TypeError) as exc:
        print(f"view_bp3_run: {exc}", file=sys.stderr)
        return 1
    try:
        open_chart(chart, args.browser)
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
        print(f"Chart is ready, but the browser was not opened: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
