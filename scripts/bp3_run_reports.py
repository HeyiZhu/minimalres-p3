"""Generate chart views from a checked inspection, using degree pages for large exports."""

from collections import Counter
from contextlib import contextmanager
import hashlib
import json
from pathlib import Path

from bp3_report import generate_chart, generate_e2_chart, prepare_e2, write_complex_reports


PAGE_THRESHOLD = 32 * 1024 * 1024


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def report_source_hashes():
    scripts = Path(__file__).resolve().parent
    return {name: sha256(scripts/name) for name in (
        "bp3_report.py", "bp3_run_reports.py", "view_bp3_run.py", "bp3_cohomology.py",
        "bp3_greek_names.py", "bp3_coefficients.py", "bp3_factored_coefficients.py",
        "reduce_bp3.py", "bp3_local_reduce.py", "bp3_local_linear.py",
        "bp3_large_input.py", "bp3_paged_chart.py",
    )}


@contextmanager
def inspection(path):
    if path.stat().st_size <= PAGE_THRESHOLD:
        with path.open(encoding="utf-8") as stream:
            yield json.load(stream), None
    else:
        from bp3_large_input import LargeInspection
        with LargeInspection(path) as inputs:
            yield inputs.core, inputs


def render_reports(path, output, digest, include_text=False):
    with inspection(path) as (core, inputs):
        e2, familiar = prepare_e2(core, digest)
        generate_e2_chart(core, e2, output)
        if inputs is None:
            if include_text:
                write_complex_reports(core, output)
            counts = generate_chart(core, output, familiar)
        else:
            from bp3_paged_chart import base_registry, emit_index, emit_slice
            cochains, bounds = core["cochains"], core["bounds"]
            counts = Counter(entry["cycle_check"]["status"] for degree in cochains
                             if degree["s"] <= bounds["report_s_max"] for entry in degree["basis"])
            registry = base_registry(cochains)
            for t in inputs.degrees:
                emit_slice(inputs.slice(t), output, familiar, registry)
            emit_index(cochains, bounds, output)
            if include_text:
                tables = ({"s": row["s"], "entries": inputs.table_entries(row["s"])}
                          for row in core["bockstein_tables"])
                write_complex_reports({**core, "bockstein_tables": tables}, output)
        return core["bounds"], core["verification"], counts, e2["summary"]
