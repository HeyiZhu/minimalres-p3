"""Offline primitive chart pages for large sphere resolutions."""

from base64 import b64encode
from collections import Counter, defaultdict
from gzip import compress
from html import escape
import json
from math import log2
from pathlib import Path

from bp3_report import COLORS, PRIMITIVE_TITLE, STATUS_LABELS, basis_id, chart_html


def base_registry(cochains):
    """Map each [s-g] to the original primitive basis ID and degree of its unit monomial."""
    return {
        f"[{block['s']}-{basis['gen_pos']}]": {
            "id": basis_id(block["s"], basis["index"]), "t": basis["internal_t"],
        }
        for block in cochains for basis in block["basis"]
        if not any(basis["monomial_exponents"])
    }


def emit_slice(data_for_t, output_dir, familiar_names, global_base_registry):
    """Write a homogeneous slice, including its stored outgoing differential context."""
    blocks = data_for_t["cochains"]
    degrees = {basis["internal_t"] for block in blocks for basis in block["basis"]}
    if len(degrees) != 1:
        raise ValueError("a primitive chart page requires exactly one internal degree")
    internal_t, = degrees
    bounds = data_for_t["bounds"]
    statuses = Counter()
    external_bases = {}
    local_names = {}
    for block in blocks:
        for basis in block["basis"]:
            if block["s"] <= bounds["report_s_max"]:
                statuses[basis["cycle_check"]["status"]] += 1
            key = f"[{block['s']}-{basis['gen_pos']}]"
            source = global_base_registry[key]
            if source["t"] != internal_t:
                external_bases[key] = source
            identifier = basis_id(block["s"], basis["index"])
            if identifier in familiar_names:
                local_names[identifier] = familiar_names[identifier]
    packed_tables = {}
    for table in data_for_t["bockstein_tables"]:
        if table["entries"]:
            raw = json.dumps(table["entries"], separators=(",", ":")).encode()
            packed_tables[table["s"]] = b64encode(compress(raw, compresslevel=1, mtime=0)).decode("ascii")
    term_count = sum(len(row["terms"]) for block in data_for_t["differentials"] for row in block["rows"])
    data = dict(data_for_t, slice_t=internal_t, external_bases=external_bases,
                selected_arrows=term_count > 4000, bockstein_tables=[], packed_bockstein=packed_tables)
    legend = "".join(
        f'<li><span style="color:{COLORS.get(status, "#727783")}">●</span> '
        f'{escape(STATUS_LABELS.get(status, status))}: {count}</li>'
        for status, count in sorted(statuses.items())
    )
    summary = (f"Internal degree t = {internal_t}; displayed s ≤ {bounds['report_s_max']}; "
               f"stored resolution length {bounds['resolution_length']}; "
               f"verification modulo 3^{bounds['known_digits']}.")
    destination = Path(output_dir) / f"chart-t{internal_t}.html"
    with destination.open("w", encoding="utf-8") as output:
        output.write(chart_html(data, legend, summary, familiar_names=local_names))
        output.write("\n")
    return destination


def emit_index(cochains, bounds, output_dir):
    """Write the clickable bidegree overview and route old #pS_i links to their page."""
    routes = {}
    cells = defaultdict(list)
    for block in cochains:
        filtration = block["s"]
        for basis in block["basis"]:
            identifier = basis_id(filtration, basis["index"])
            internal_t = basis["internal_t"]
            routes[identifier] = internal_t
            if filtration <= bounds["report_s_max"]:
                cells[filtration, internal_t].append(identifier)

    min_stem = min([0] + [t - s for s, t in cells])
    max_stem = max([1] + [t - s for s, t in cells])
    max_s = bounds["report_s_max"]
    step = 18
    left, top = 45, 50
    bottom = top + step * max_s
    width = max(680, left + (max_stem - min_stem + 1) * step + 20)
    height = bottom + 52
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
           f'viewBox="0 0 {width} {height}" role="group" aria-labelledby="title desc">',
           f'<title id="title">{PRIMITIVE_TITLE}</title>',
           '<desc id="desc">Each mark opens the primitive cochains in that bidegree. '
           'Larger marks indicate more basis elements.</desc>',
           '<rect width="100%" height="100%" fill="#fffef8"/>',
           '<g font-family="system-ui,sans-serif" fill="#253547">',
           '<text x="12" y="22" font-size="13">Primitive cochain degree s</text>']
    for filtration in range(max_s + 1):
        y = bottom - step * filtration
        svg.append(f'<path d="M{left-10},{y} H{width-14}" stroke="#e1e5e7"/>')
        if filtration % 2 == 0 or filtration == max_s:
            svg.append(f'<text x="{left-16}" y="{y+4}" text-anchor="end" font-size="11">{filtration}</text>')
    for stem in range(min_stem, max_stem + 1):
        if stem % 4:
            continue
        x = left + step * (stem - min_stem)
        svg.append(f'<path d="M{x},{top-10} V{bottom+8}" stroke="#e1e5e7"/>')
        svg.append(f'<text x="{x}" y="{bottom+24}" text-anchor="middle" font-size="11">{stem}</text>')
    svg.append(f'<text x="{left}" y="{bottom+44}" font-size="13">Stem t−s</text>')
    for (filtration, internal_t), ids in sorted(cells.items()):
        count = len(ids)
        stem = internal_t - filtration
        x = left + step * (stem - min_stem)
        y = bottom - step * filtration
        radius = min(7.5, 2.8 + .68 * log2(count))
        label = f"Stem {stem}, s={filtration}, t={internal_t}, rank {count}"
        svg.append(f'<a href="chart-t{internal_t}.html#{ids[0]}" aria-label="{label}">'
                   f'<title>{label}</title><circle cx="{x}" cy="{y}" r="8" fill="transparent"/>'
                   f'<circle cx="{x}" cy="{y}" r="{radius:.2f}" fill="#356579"/></a>')
    svg.append('</g></svg>')
    picture = "\n".join(svg)
    links = " ".join(f'<a href="chart-t{t}.html">{t}</a>' for t in sorted(set(routes.values())))
    router = json.dumps(routes, separators=(",", ":"))
    title = escape(PRIMITIVE_TITLE)
    html = f'''<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title}</title><style>
*{{box-sizing:border-box}}body{{margin:0 auto;padding:24px;max-width:1640px;background:#f4f6f7;color:#253547;font:15px/1.5 system-ui,sans-serif}}h1{{font-size:26px;margin:0 0 8px}}a{{color:#075b91}}
nav,.chart,details{{background:white;border:1px solid #dbe1e5;border-radius:8px;padding:12px;margin:12px 0}}
.chart{{padding:0;overflow:auto}}svg{{display:block}}.degrees a{{display:inline-block;margin:2px 5px}}summary{{cursor:pointer}}
</style></head><body><h1>{title}</h1>
<p>Each mark opens the cochains in its bidegree. Its size indicates the rank. Internal degree t ≤ {bounds["max_internal_degree"]}, cochain degree s ≤ {max_s}.</p>
<nav><a href="anss-e2.html">Open additive ANSS E₂ →</a> · <a href="primitive-complex.svg">Overview SVG</a> ·
<a href="complex.txt">Readable complex</a> · <a href="complex.tex">LaTeX report</a> · <a href="complex.json">Primitive data</a> · <a href="../manifest.json">Run manifest</a></nav>
<details><summary>Browse by internal degree t</summary><div class="degrees">{links}</div></details>
<div class="chart" tabindex="0" aria-label="Scrollable primitive bidegree chart">{picture}</div>
<script>
const degrees={router};
function openSelectedDegree() {{
    const id=location.hash.slice(1);
    if (Object.prototype.hasOwnProperty.call(degrees,id))
        location.replace('chart-t'+degrees[id]+'.html#'+id);
}}
window.addEventListener('hashchange',openSelectedDegree);
openSelectedDegree();
</script></body></html>
'''
    output = Path(output_dir)
    (output / "primitive-complex.svg").write_text(picture + "\n", encoding="utf-8")
    (output / "chart.html").write_text(html, encoding="utf-8")
