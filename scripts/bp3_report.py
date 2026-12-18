"""Readable views of the sphere's primitive complex and additive ANSS E2."""

from collections import Counter, defaultdict
from html import escape
import json
from pathlib import Path
from string import Template

from bp3_coefficients import coefficient_notation
from bp3_factored_coefficients import factored_notation

STATUS_LABELS = {
    "cycle_mod_precision": "cycle modulo recorded precision",
    "noncycle": "noncycle",
    "truncated_noncycle": "noncycle above table cutoff",
    "unknown_missing_differential": "unknown: outgoing differential missing",
}
COLORS = {
    "cycle_mod_precision": "#287b59",
    "noncycle": "#b33e45",
    "truncated_noncycle": "#bc7c12",
    "unknown_missing_differential": "#727783",
}
PRIMITIVE_TITLE = "Primitive cochain complex for the 3-local sphere"
ANSS_TITLE = "Additive Adams–Novikov E₂ for the 3-local sphere"


def tex_escape(text):
    replacements = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$",
                    "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}",
                    "~": r"\textasciitilde{}", "^": r"\textasciicircum{}"}
    return "".join(replacements.get(ch, ch) for ch in str(text))


def basis_id(s, index):
    return f"p{s}_{index}"


def basis_notation(s, basis):
    monomial = " ".join(
        f"v_{i}" + (f"^{power}" if power != 1 else "")
        for i, power in enumerate(basis["monomial_exponents"], 1) if power
    )
    return f"{monomial}[{s}-{basis['gen_pos']}]"


def format_vector(terms, s):
    if not terms:
        return "0"
    pieces = []
    for term in terms:
        coefficient = int(term["coefficient"])
        if not coefficient:
            continue
        label = basis_id(s, term["index"])
        magnitude = abs(coefficient)
        body = label if magnitude == 1 else f"{magnitude}*{label}"
        if not pieces:
            pieces.append(("-" if coefficient < 0 else "") + body)
        else:
            pieces.append((" - " if coefficient < 0 else " + ") + body)
    return "".join(pieces) or "0"


def check_description(check, residual_s):
    status = check["status"]
    result = STATUS_LABELS.get(status, status)
    result += f"; N={check['known_digits']}"
    if check.get("cutoff") is not None:
        result += f"; cutoff={check['cutoff']}"
    if check.get("residual"):
        result += f"; residual={format_vector(check['residual'], residual_s)}"
    return result


def format_name(name):
    if name is None:
        return "none"
    packed = name.get("packed_name")
    suffix = "; packed name=(" + ", ".join(map(str,packed)) + ")" if packed is not None else ""
    return f"filtration={name.get('filtration')}; cogenerator={name.get('gen_pos')}" + suffix


def report_lines(data):
    return list(iter_report_lines(data))


def iter_report_lines(data):
    bounds = data["bounds"]
    n = bounds["known_digits"]
    yield from [
        "BP at p=3: bounded primitive-complex report",
        "=" * 47,
        "These are primitive cochain basis elements and filtered table records, not an Ext basis.",
        "The stored coefficients have 40 digits; checks below use the stated N known digits.",
        "A cycle modulo 3^N is a congruence check, not an exact integral cycle certificate.",
        "No torsion orders, free summands, or complete ANSS E2 groups are certified here.",
        "The label v_I[s-g] denotes eta_R(v_I)[s-g], using the right unit.",
        "The identifiers p{s}_i include the cohomological degree s and primitive basis index i.",
        "",
        f"Internal degree t <= {bounds['max_internal_degree']}; stored cohomological degrees 0..{bounds['resolution_length']}.",
        f"Requested report/chart degrees s <= {bounds['report_s_max']}; verification precision N={n}.",
        f"Bockstein cutoff mode: {bounds['bockstein_cutoff_mode']}; per-source cutoffs: {bounds['bockstein_cutoffs']}.",
        "Degrees above the requested report range are retained as context for outgoing-map checks.",
        "",
        "Verification",
        "------------",
    ]
    verification = data["verification"]
    chain = verification["chain_check"]
    yield from [
        "Saved primitive maps agree with reconstruction: " + ("yes" if verification["saved_maps_match_reconstruction"] else "NO"),
        f"Chain check: {chain['status']}; N={chain['known_digits']}; differential rows={chain['rows_checked']}; composable rows={chain['compositions_checked']}.",
    ]
    for degree in data["cochains"]:
        s = degree["s"]
        context = " [context]" if s > bounds["report_s_max"] else ""
        yield from ("", f"Primitive cochain basis C^{s}{context}", "-" * 38)
        if "cofree_cogenerators" in degree:
            generators = degree["cofree_cogenerators"]
            yield "Cofree cogenerators: " + ("; ".join(
                f"g{g['gen_pos']} (t={g['internal_t']}, raw position={g['raw_position']})" for g in generators) or "none")
        if not degree["basis"]:
            yield "(zero group in the stored internal-degree range)"
        for b in degree["basis"]:
            kind = "cofree cogenerator primitive" if not any(b.get("monomial_exponents", [])) else "coefficient monomial primitive"
            yield f"{basis_id(s,b['index'])}: {basis_notation(s,b)}; t={b['internal_t']}, s={s}, stem={b['stem']}; {kind}"
            yield "  " + check_description(b["cycle_check"], s+1)
    yield from ("", "Primitive differentials", "----------------------")
    for differential in data["differentials"]:
        s = differential["source_s"]
        yield f"d: C^{s} -> C^{differential['target_s']}"
        if not differential["rows"]:
            yield "  (no source basis elements)"
        for row in differential["rows"]:
            yield f"  d({basis_id(s,row['source_index'])}) = {format_vector(row['terms'], s+1)}"
    yield from ("", "Coefficient Bockstein table records", "-----------------------------------",
                "Tagged records save u and du. Untagged full_cycle may be a filtered approximation.",
                "The displayed differential length is table information, not a certified Ext order.")
    for table in data.get("bockstein_tables", []):
        s = table["s"]
        yield f"Table in C^{s}:"
        for entry in table["entries"]:
            yield f"  entry {entry['entry_index']}: {entry['kind']}; t={entry.get('internal_t')}; cycle name: {format_name(entry.get('cycle_name'))}"
            if entry["kind"] == "tagged":
                yield f"    full_tag (C^{s-1}) = {format_vector(entry['full_tag'], s-1)}"
                witness = entry.get('witness_check')
                witness_text = f"{witness['status']}, N={witness['known_digits']}" if witness else "not supplied"
                yield f"    diff_length = {entry.get('diff_length', 'not supplied')}; witness check: {witness_text}"
            yield f"    full_cycle (C^{s}) = {format_vector(entry['full_cycle'], s)}"
            yield "    " + check_description(entry["cycle_check"], s+1)


def chart_svg(data, interactive=False, e2=None):
    """Render either view on the same stem and filtration axes."""
    requested = data["bounds"]["report_s_max"]
    primitive_points = [(degree["s"], b) for degree in data["cochains"]
                        if degree["s"] <= requested for b in degree["basis"]]
    if "slice_t" in data:
        requested = max((s for s, _ in primitive_points), default=0)
    stems = [b["stem"] for _, b in primitive_points] or [0]
    if e2 is None:
        points = [{
            "s": s, "stem": b["stem"], "key": (s, b["index"]), "id": basis_id(s,b["index"]),
            "label": basis_notation(s,b), "color": COLORS.get(b["cycle_check"]["status"], "#727783"),
            "detail": (STATUS_LABELS.get(b["cycle_check"]["status"], b["cycle_check"]["status"])
                       if data.get("selected_arrows") else check_description(b["cycle_check"], s+1)),
        } for s,b in primitive_points]
    else:
        points = []
        for group in e2["groups"]:
            for factor in group["factors"]:
                order = factor["order"]
                name = factor.get("familiar_name")
                points.append({
                    "s": group["s"], "stem": group["stem"], "key": factor["id"], "id": factor["id"],
                    "label": name["label"] if name else factor.get("cochain_label", factor["id"]),
                    "color": "#287b59" if order is None else "#3c549d",
                    "detail": "free unit" if order is None else f"cyclic summand of order {order}",
                })
            if group["status"].startswith("unresolved"):
                unresolved_id = f'u{group["s"]}_{group["internal_t"]}'
                points.append({
                    "s": group["s"], "stem": group["stem"], "key": unresolved_id, "id": unresolved_id,
                    "label": "?", "color": "#9b650c", "detail": "cohomology unresolved",
                })
    xmin = min(stems) if "slice_t" in data else min(0, min(stems))
    xmax = max(xmin + 1, max(stems))
    buckets = defaultdict(list)
    for point in points:
        buckets[(point["stem"], point["s"])].append(point)
    multiplicity = max((len(members) for members in buckets.values()),default=1)
    step_x, step_y = 57, max(108,44+14*multiplicity)
    left, top = 67, 73
    dense = data.get("selected_arrows", False)
    columns = 12
    if dense:
        step_x = 190
        step_y = max(108, 50 + 14*((multiplicity+columns-1)//columns))
        left = 128
        top += step_y//2
    label_space = 7*max((len(point["label"]) for point in points), default=8)
    width = max(760, left + (xmax-xmin+1)*step_x + label_space)
    height = max(320, top + (requested+1)*step_y + 77)
    locations, preferred_lanes = {}, {}
    for (stem, s), members in buckets.items():
        for order, point in enumerate(members):
            if dense:
                row, column = divmod(order, columns)
                row_count = (len(members)+columns-1)//columns
                in_row = min(columns, len(members)-row*columns)
                dx, dy = 14*(column-(in_row-1)/2), 14*(row-(row_count-1)/2)
            else:
                dx = (order-(len(members)-1)/2) * min(14, 38/max(1,len(members)-1))
                dy = 0
            locations[point["key"]] = (left+(stem-xmin)*step_x+dx, top+(requested-s)*step_y+dy)
            preferred_lanes[point["key"]] = order
    role = "group" if interactive else "img"
    canvas_id = ' id="chart-canvas"' if interactive else ''
    svg = [f'<svg{canvas_id} xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="{role}" aria-labelledby="title desc">',
           f'<title id="title">{PRIMITIVE_TITLE if e2 is None else ANSS_TITLE}</title>',
           '<desc id="desc">' + ("Dots are primitive cochain basis elements. Arrows are differential terms." if e2 is None
                                 else "Dots are additive cyclic generators. Question marks denote unresolved groups.") + '</desc>',
           '<defs><marker id="arrow" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto"><path d="M0,0 L8,4 L0,8 Z" fill="#8e9aa8"/></marker></defs>',
           '<rect width="100%" height="100%" fill="#fffef8"/>',
           '<g font-family="system-ui,sans-serif" fill="#253547">',
           f'<text x="24" y="28" font-size="18" font-weight="600">{PRIMITIVE_TITLE if e2 is None else ANSS_TITLE}</text>',
           '<text x="24" y="48" font-size="12">x = stem (t−s), y = ' +
           ('cochain degree s' if e2 is None else 'ANSS filtration s') + '</text>']
    bottom = top+requested*step_y
    for stem in range(xmin,xmax+1):
        x = left+(stem-xmin)*step_x
        svg += [f'<line x1="{x}" y1="{top-20}" x2="{x}" y2="{bottom+25}" stroke="#e1e5e7"/>',
                f'<text x="{x}" y="{bottom+step_y-8}" text-anchor="middle" font-size="12">{stem}</text>']
    for s in range(requested+1):
        yy = top+(requested-s)*step_y
        svg += [f'<line x1="{left-20}" y1="{yy}" x2="{width-24}" y2="{yy}" stroke="#e1e5e7"/>',
                f'<text x="{left-32}" y="{yy+4}" text-anchor="end" font-size="12">{s}</text>']
    if data.get("selected_arrows"):
        svg.append('<g id="selected-edges"></g>')
    for differential in data["differentials"] if e2 is None and not data.get("selected_arrows") else []:
        s = differential["source_s"]
        for row in differential["rows"]:
            source = locations.get((s,row["source_index"]))
            if source is None:
                continue
            for term in row["terms"]:
                target = locations.get((s+1,term["index"]))
                if target is None or int(term["coefficient"]) == 0:
                    continue
                x1,y1 = source; x2,y2 = target
                description = f"d({basis_id(s,row['source_index'])}) contains {term['coefficient']}*{basis_id(s+1,term['index'])}"
                svg += [f'<g><title>{escape(description)}</title>',
                        f'<line x1="{x1:.2f}" y1="{y1-7:.2f}" x2="{x2:.2f}" y2="{y2+10:.2f}" stroke="transparent" stroke-width="12"/>',
                        f'<line x1="{x1:.2f}" y1="{y1-7:.2f}" x2="{x2:.2f}" y2="{y2+10:.2f}" stroke="#8e9aa8" stroke-width="1.3" marker-end="url(#arrow)"/></g>']
    lanes = defaultdict(list)
    for point in sorted(points, key=lambda p: (p["s"], locations[p["key"]][0])):
        x,y = locations[point["key"]]
        description = f"{point['id']}: {point['label']}; stem={point['stem']}, s={point['s']}. {point['detail']}"
        attributes = (f' class="basis-dot" data-basis-id="{point["id"]}" role="button" tabindex="0" aria-pressed="false" aria-label="{escape(description, quote=True)}"'
                      if interactive else '')
        ring = (f'<circle class="selection-ring" cx="{x:.2f}" cy="{y:.2f}" r="10" fill="none" stroke="#102d50" stroke-width="2" opacity="0"/>'
                if interactive else '')
        unresolved = point["label"] == "?"
        mark = (f'<text x="{x:.2f}" y="{y+4:.2f}" text-anchor="middle" font-weight="700" fill="{point["color"]}">?</text>'
                if unresolved else f'<circle cx="{x:.2f}" cy="{y:.2f}" r="6" fill="{point["color"]}" stroke="white" stroke-width="1.5"/>')
        label = point["label"]
        label_x = x+9
        lane = preferred_lanes[point["key"]]
        right_edges = lanes[point["s"]]
        while lane < len(right_edges) and right_edges[lane] > label_x:
            lane += 1
        while len(right_edges) <= lane:
            right_edges.append(0)
        printed = (not unresolved and 17+13*lane < step_y-21
                   and (not dense or len(buckets[(point["stem"],point["s"])]) == 1))
        if printed:
            right_edges[lane] = label_x+7*len(label)
        svg += [f'<g{attributes}><title>{escape(description)}</title>{ring}{mark}',
                f'<text x="{label_x:.2f}" y="{y+17+13*lane:.2f}" font-size="10">{escape(label)}</text>' if printed else '',
                '</g>']
    footer = ("Outgoing maps beyond the displayed s range are retained in the report." if e2 is None
              else "Additive groups only. No Adams–Novikov differentials or product lines are drawn.")
    svg += [f'<text x="24" y="{height-19}" font-size="12">{footer}</text>', '</g></svg>']
    return "\n".join(svg)


CHART_SCRIPT = r'''
(() => {
  'use strict';
  const data = JSON.parse(document.getElementById('chart-data').textContent);
  const e2 = data.anss_e2;
  const statusLabels = {
    cycle_mod_precision: 'Cycle modulo recorded precision',
    noncycle: 'Noncycle',
    truncated_noncycle: 'Nonzero differential above the table cutoff',
    unknown_missing_differential: 'Unknown: outgoing differential not recorded'
  };
  const basis = new Map();
  const classes = new Map();
  const cochains = new Map();
  const outgoing = new Map();
  const incoming = new Map();
  const records = new Map();
  const basisId = (s, i) => `p${s}_${i}`;
  const isNonzero = term => !/^-?0+$/.test(String(term.coefficient));
  const monomial = b => (b.monomial_exponents || []).map((power, i) =>
    power === 0 ? '' : `v_${i+1}${power === 1 ? '' : '^'+power}`
  ).filter(Boolean).join(' ') || '1';
  const fullNotation = record => {
    const coefficient = monomial(record.b);
    return (coefficient === '1' ? '' : coefficient) + `[${record.s}-${record.b.gen_pos}]`;
  };
  function appendIndex(index, id, value) {
    if (!index.has(id)) index.set(id, []);
    index.get(id).push(value);
  }
  for (const degree of data.cochains) {
    cochains.set(degree.s, degree);
    for (const b of degree.basis) basis.set(basisId(degree.s, b.index), {s: degree.s, b});
  }
  for (const group of e2?.groups || []) {
    for (const factor of group.factors) classes.set(factor.id, {group, factor});
    if (group.status.startsWith('unresolved')) classes.set(`u${group.s}_${group.internal_t}`, {group});
  }
  for (const differential of data.differentials) {
    for (const row of differential.rows) {
      const item = {s: differential.source_s, targetS: differential.target_s, row};
      outgoing.set(basisId(item.s, row.source_index), item);
      for (const term of row.terms.filter(isNonzero)) {
        appendIndex(incoming, basisId(item.targetS, term.index), item);
      }
    }
  }
  for (const table of data.bockstein_tables || []) {
    for (const entry of table.entries) {
      const ids = new Set((entry.full_cycle || []).filter(isNonzero).map(term => basisId(table.s, term.index)));
      if (entry.kind === 'tagged') {
        for (const term of (entry.full_tag || []).filter(isNonzero)) ids.add(basisId(table.s-1, term.index));
      }
      const match = {s: table.s, entry};
      for (const id of ids) appendIndex(records, id, match);
    }
  }

  const details = document.getElementById('dot-details');
  const title = document.getElementById('selected-dot-title');
  const content = document.getElementById('selected-dot-content');
  const picker = document.getElementById('basis-picker');

  // Scale the SVG itself so the scrollbars follow the visible chart size. The
  // side panel and all cochain data stay independent of the zoom level.
  const viewport = document.getElementById('chart-viewport');
  const canvas = document.getElementById('chart-canvas');
  const zoomOut = document.getElementById('zoom-out');
  const zoomIn = document.getElementById('zoom-in');
  const zoomLabel = document.getElementById('zoom-label');
  const workspace = document.getElementById('chart-workspace');
  const divider = document.getElementById('panel-divider');
  const naturalWidth = Number(canvas.getAttribute('width'));
  const naturalHeight = Number(canvas.getAttribute('height'));
  const minimumZoom = 0.01, maximumZoom = 3;
  let zoom = 1, fitMode = false, panelWidth = 360, drag = null;
  function setZoom(requested) {
    const next = Math.max(minimumZoom, Math.min(maximumZoom, requested));
    const centerX = (viewport.scrollLeft + viewport.clientWidth/2)/zoom;
    const centerY = (viewport.scrollTop + viewport.clientHeight/2)/zoom;
    canvas.style.width = `${naturalWidth*next}px`;
    canvas.style.height = `${naturalHeight*next}px`;
    viewport.scrollLeft = Math.max(0, centerX*next - viewport.clientWidth/2);
    viewport.scrollTop = Math.max(0, centerY*next - viewport.clientHeight/2);
    zoom = next;
    zoomLabel.textContent = `${Math.round(zoom*100)}%`;
    zoomOut.disabled = zoom <= minimumZoom;
    zoomIn.disabled = zoom >= maximumZoom;
  }
  function fitWidth() {
    fitMode = true;
    setZoom((viewport.clientWidth - 2)/naturalWidth);
    viewport.scrollLeft = 0;
  }
  zoomOut.addEventListener('click', () => { fitMode = false; setZoom(zoom/1.25); });
  zoomIn.addEventListener('click', () => { fitMode = false; setZoom(zoom*1.25); });
  document.getElementById('zoom-reset').addEventListener('click', () => { fitMode = false; setZoom(1); });
  document.getElementById('zoom-fit').addEventListener('click', fitWidth);

  function panelBounds() {
    return {minimum: 280, maximum: Math.max(280, Math.min(760, workspace.clientWidth - 318))};
  }
  function setPanelWidth(requested) {
    const {minimum, maximum} = panelBounds();
    panelWidth = Math.max(minimum, Math.min(maximum, requested));
    workspace.style.setProperty('--panel-width', `${panelWidth}px`);
    divider.setAttribute('aria-valuemin', minimum);
    divider.setAttribute('aria-valuemax', maximum);
    divider.setAttribute('aria-valuenow', Math.round(panelWidth));
    divider.setAttribute('aria-valuetext', `Details panel width ${Math.round(panelWidth)} pixels`);
    if (fitMode) fitWidth();
  }
  divider.addEventListener('pointerdown', event => {
    if (event.button !== 0) return;
    event.preventDefault();
    drag = {pointer: event.pointerId, x: event.clientX, width: panelWidth};
    divider.setPointerCapture(event.pointerId);
    workspace.dataset.resizing = 'true';
  });
  divider.addEventListener('pointermove', event => {
    if (drag && drag.pointer === event.pointerId) setPanelWidth(drag.width + drag.x - event.clientX);
  });
  function finishResize(event) {
    if (!drag || drag.pointer !== event.pointerId) return;
    drag = null;
    workspace.dataset.resizing = 'false';
    if (divider.hasPointerCapture(event.pointerId)) divider.releasePointerCapture(event.pointerId);
  }
  divider.addEventListener('pointerup', finishResize);
  divider.addEventListener('pointercancel', finishResize);
  divider.addEventListener('lostpointercapture', finishResize);
  divider.addEventListener('dblclick', () => setPanelWidth(360));
  divider.addEventListener('keydown', event => {
    const step = event.shiftKey ? 50 : 20;
    const {minimum, maximum} = panelBounds();
    const widths = {ArrowLeft: panelWidth+step, ArrowRight: panelWidth-step, Home: minimum, End: maximum};
    if (Object.prototype.hasOwnProperty.call(widths, event.key)) {
      event.preventDefault();
      setPanelWidth(widths[event.key]);
    }
  });
  window.addEventListener('resize', () => setPanelWidth(panelWidth));
  setZoom(1);
  setPanelWidth(panelWidth);

  function element(tag, text, className) {
    const node = document.createElement(tag);
    if (text !== undefined) node.textContent = text;
    if (className) node.className = className;
    return node;
  }
  function basisButton(id) {
    const button = element('button', id, 'basis-link');
    button.type = 'button';
    button.dataset.targetBasis = id;
    button.disabled = !basis.has(id);
    if (basis.has(id)) button.title = fullNotation(basis.get(id));
    button.addEventListener('click', () => selectBasis(id, true));
    return button;
  }
  function appendVector(parent, terms, s) {
    const nonzero = terms.filter(isNonzero);
    if (!nonzero.length) { parent.append('0'); return; }
    nonzero.forEach((term, index) => {
      const raw = String(term.coefficient);
      const display = term.display_coefficient || raw;
      const negative = display.startsWith('-');
      const magnitude = negative ? display.slice(1) : display;
      parent.append(index ? (negative ? ' − ' : ' + ') : (negative ? '−' : ''));
      if (magnitude !== '1') parent.append(magnitude.replaceAll('-', '−') + '·');
      const id = basisId(s, term.index);
      if (e2) {
        const record = basis.get(id);
        const link = element('a', record ? fullNotation(record) : id, 'basis-link');
        link.href = 'chart.html#'+id;
        link.title = display === raw ? id : id + ' (integer residue of this coefficient ' + raw + ')';
        parent.append(link);
      } else {
        parent.append(basisButton(id));
      }
    });
  }
  function formula(item) {
    const line = element('div', undefined, 'formula');
    line.append('d(', basisButton(basisId(item.s, item.row.source_index)), ') = ');
    appendVector(line, item.row.terms, item.targetS);
    return line;
  }
  function section(label) {
    const node = element('section', undefined, 'detail-section');
    node.append(element('h3', label));
    content.append(node);
    return node;
  }
  function fact(list, label, value) {
    list.append(element('dt', label));
    const cell = element('dd');
    cell.append(value);
    list.append(cell);
  }
  function renderFamiliar(name, id) {
    if (!name) return;
    const familiar = section(name.kind === 'decomposable' ? 'Familiar product' : 'Familiar name');
    familiar.append(element('div', name.label, 'full-notation'));
    if (name.explanation) familiar.append(element('p', name.explanation, 'small-note'));
    if (name.source_url) {
      const source = element('a', name.source_title || 'Reference');
      source.href = name.source_url;
      familiar.append(source);
    }
    if (id) {
      const line = element('p');
      const link = element('a', 'Open the corresponding E₂ generator');
      link.href = 'anss-e2.html#'+id;
      line.append(link);
      familiar.append(line);
    }
  }
  function renderClass(id) {
    const {group, factor} = classes.get(id);
    title.textContent = factor?.familiar_name?.label || factor?.cochain_label || id;
    content.replaceChildren();
    const facts = element('dl', undefined, 'facts');
    fact(facts, 'Coordinates', `stem ${group.stem}, ANSS filtration s=${group.s}`);
    fact(facts, 'Internal degree', `t=${group.internal_t}`);
    if (factor) fact(facts, 'Summand ID', id);
    fact(facts, 'Additive summand', factor
      ? (factor.order === null ? 'ℤ₍₃₎ · 1' : `ℤ/${factor.order}`)
      : 'Unresolved');
    if (group.incoming_rank !== null && group.outgoing_rank !== null) {
      fact(facts, 'Visible ranks', `incoming ${group.incoming_rank} + outgoing ${group.outgoing_rank}; cochains ${group.basis_rank}`);
    }
    content.append(facts);
    if (!factor) {
      const reason = {
        unresolved_rank_not_saturated: 'The visible incoming and outgoing ranks do not determine the exact group.',
        unresolved_missing_outgoing: 'The outgoing primitive differential is unavailable.',
        unresolved_missing_incoming: 'The incoming primitive differential is unavailable.'
      };
      content.append(element('p', reason[group.status] || group.status.replaceAll('_', ' '), 'context-note'));
      return;
    }
    renderFamiliar(factor.familiar_name);
    if (!factor.familiar_name) {
      const explanation = group.factors.length > 1
        ? 'This bidegree has several summands. Assigning a Greek-letter name requires identifying its coordinates among them.'
        : 'The name catalog has no identification for this summand.';
      content.append(element('p', explanation, 'small-note'));
    }
    const representative = section('Primitive cocycle representative');
    const vector = element('div', undefined, 'formula');
    if (factor.factored_representative) {
      const {unit, terms} = factor.factored_representative;
      vector.append(unit.replaceAll('-', '−') + '·(');
      appendVector(vector, terms, group.s);
      vector.append(')');
    } else {
      appendVector(vector, factor.representative, group.s);
    }
    representative.append(vector);
    representative.append(element('p', `The chart chose this generator from the primitive differentials. Its differential vanishes modulo 3^${factor.cycle_known_digits}, and its coordinates represent the class modulo 3^${factor.representative_digits}.`, 'small-note'));
    if (factor.factored_representative || factor.representative.some(term => term.display_coefficient)) {
      representative.append(element('p', `The coefficient formulas give the stored residues modulo 3^${factor.cycle_known_digits}. The cochain arguments below use their integer values.`, 'small-note'));
    }
    if (factor.familiar_name?.kind === 'decomposable') {
      representative.append(element('p', 'A signed Yoneda lift can return another cocycle in this summand. The product name identifies the generator up to a unit.', 'small-note'));
    }
    const argumentsLine = [`--s ${group.s}`, `--t ${group.internal_t}`];
    for (const term of factor.representative.filter(isNonzero)) {
      argumentsLine.push(`--term ${basisId(group.s, term.index)}=${term.coefficient}`);
    }
    representative.append(element('h4', 'Cochain arguments'),
      element('code', argumentsLine.join(' '), 'cochain-arguments'));
    if (factor.boundary_preimage !== null) {
      const witness = section('Annihilator witness');
      const line = element('div', undefined, 'formula');
      line.append('d(');
      appendVector(line, factor.boundary_preimage, group.s-1);
      line.append(`) = ${factor.order} · (representative) mod 3^${factor.representative_digits}`);
      witness.append(line);
    }
  }
  function checkNote(check, residualS) {
    const note = element('div', undefined, 'check-note');
    note.append(element('p', statusLabels[check.status] || check.status, 'status '+check.status));
    note.append(element('p', `Checked modulo 3^${check.known_digits}.`, 'small-note'));
    if (check.status !== 'unknown_missing_differential') {
      const residual = element('div', undefined, 'formula');
      residual.append('Differential residual = ');
      appendVector(residual, check.residual || [], residualS);
      note.append(residual);
    }
    return note;
  }
  function renderRecords(id) {
    let matches = records.get(id) || [];
    const selected = basis.get(id);
    const tables = [selected.s, selected.s + 1].filter(s => data.packed_bockstein?.[s]);
    if (!matches.length && !tables.length) return;
    const disclosure = element('details', undefined, 'table-records');
    const heading = 'Bockstein records involving this basis element';
    const summary = element('summary', tables.length ? heading : `${heading} (${matches.length})`);
    disclosure.append(summary);
    disclosure.append(element('p', 'These are filtered table records, not a list of Ext generators. An untagged full_cycle may have a nonzero differential.', 'small-note'));
    function recordCard(match) {
      const {s, entry} = match;
      const card = element('div', undefined, 'record-card');
      card.append(element('h4', `C^${s}, entry ${entry.entry_index}: ${entry.kind}`));
      if (entry.kind === 'tagged') {
        const preimage = element('div', undefined, 'formula');
        preimage.append('full_tag = ');
        appendVector(preimage, entry.full_tag || [], s-1);
        card.append(preimage);
      }
      const cycle = element('div', undefined, 'formula');
      cycle.append('full_cycle = ');
      appendVector(cycle, entry.full_cycle || [], s);
      card.append(cycle, checkNote(entry.cycle_check, s+1));
      return card;
    }
    if (data.slice_t === undefined) {
      for (const match of matches) disclosure.append(recordCard(match));
    } else {
      const cards = element('div');
      const controls = element('div');
      const previous = element('button', 'Previous records');
      const next = element('button', 'Next records');
      const position = element('span');
      controls.append(previous, position, next);
      const pageSize = 12;
      let first = 0;
      function showPage(start) {
        first = start;
        const end = Math.min(start + pageSize, matches.length);
        cards.replaceChildren(...matches.slice(start, end).map(recordCard));
        position.textContent = ` ${start + 1}–${end} of ${matches.length} `;
        previous.disabled = start === 0;
        next.disabled = end === matches.length;
      }
      previous.addEventListener('click', () => showPage(first - pageSize));
      next.addEventListener('click', () => showPage(first + pageSize));
      let loaded = false;
      disclosure.addEventListener('toggle', async () => {
        if (!disclosure.open || loaded) return;
        loaded = true;
        if (tables.length) {
          cards.textContent = 'Reading the saved records…';
          try {
            for (const s of tables) {
              const encoded = atob(data.packed_bockstein[s]);
              const bytes = new Uint8Array(encoded.length);
              for (let i=0; i<encoded.length; i++) bytes[i] = encoded.charCodeAt(i);
              const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
              const entries = await new Response(stream).json();
              if (!disclosure.isConnected) return;
              for (const entry of entries) {
                const vector = s === selected.s ? entry.full_cycle : entry.full_tag;
                if ((s === selected.s || entry.kind === 'tagged') &&
                    vector?.some(term => term.index === selected.b.index && isNonzero(term))) {
                  matches.push({s, entry});
                }
              }
            }
          } catch (err) {
            cards.textContent = 'Could not read the compressed records. Open this page in a browser supporting gzip DecompressionStream, or consult complex.txt.';
            return;
          }
          summary.textContent = `${heading} (${matches.length})`;
        }
        if (matches.length > pageSize) disclosure.insertBefore(controls, cards);
        if (matches.length) showPage(first);
        else cards.textContent = 'No saved record involves this basis element.';
      });
      disclosure.append(cards);
    }
    content.append(disclosure);
  }
  function renderPrimitive(id) {
    const {s, b} = basis.get(id);
    const degree = cochains.get(s);
    const context = s > data.bounds.report_s_max;
    title.textContent = id;
    content.replaceChildren();
    const notation = element('div', undefined, 'notation');
    notation.append(element('div', fullNotation({s,b}), 'full-notation'));
    content.append(notation);
    if (context) content.append(element('p', 'This basis element is in the stored context above the displayed chart.', 'context-note'));
    const facts = element('dl', undefined, 'facts');
    fact(facts, 'Coordinates', `stem ${b.stem}, cohomological degree s=${s}`);
    fact(facts, 'Internal degree', `t=${b.internal_t}`);
    const generator = (degree.cofree_cogenerators || []).find(g => g.gen_pos === b.gen_pos);
    fact(facts, 'Cofree cogenerator', `[${s}-${b.gen_pos}]` + (generator ? `, internal degree ${generator.internal_t}` : ''));
    fact(facts, 'Coefficient monomial', monomial(b));
    fact(facts, 'Stored length', `L=${data.bounds.resolution_length}`);
    const check = b.cycle_check;
    const cutoffText = check.cutoff === null || check.cutoff === undefined
      ? 'Not applicable: outgoing map unavailable'
      : `${check.cutoff} (${data.bounds.bockstein_cutoff_mode === 'constant' ? 'constant override' : 'legacy L-s-1'})`;
    fact(facts, 'Bockstein cutoff', cutoffText);
    content.append(facts);
    content.append(checkNote(check, s+1));
    const familiar = data.familiar_names?.[id];
    if (familiar) renderFamiliar(familiar, familiar.cohomology_id);
    const base = degree.basis.find(candidate => candidate.gen_pos === b.gen_pos &&
      (candidate.monomial_exponents || []).every(power => power === 0));
    const origin = section('Basis notation');
    if (base) {
      const line = element('p');
      line.append('Base cogenerator primitive: ', basisButton(basisId(s, base.index)), '.');
      origin.append(line);
    } else {
      const remote = data.external_bases?.[`[${s}-${b.gen_pos}]`];
      if (remote) {
        const link = element('a', remote.id, 'basis-link');
        link.href = `chart-t${remote.t}.html#${remote.id}`;
        const line = element('p');
        line.append('Base cogenerator primitive: ', link, ` (t=${remote.t}).`);
        origin.append(line);
      }
    }
    origin.append(element('p', 'The v-monomial labels a primitive cochain coordinate, realized using η_R. It does not assert multiplication by a v-class in Ext.', 'small-note'));
    const out = section('Outgoing differential');
    if (outgoing.has(id)) out.append(formula(outgoing.get(id)));
    else out.append(element('p', 'Outgoing differential not recorded. This does not mean it is zero.'));
    out.append(element('p', 'This d is the primitive cochain differential used to compute Ext, not a differential on the ANSS E₂ page.', 'small-note'));
    const into = section('Incoming differential rows');
    const sources = incoming.get(id) || [];
    if (!sources.length) into.append(element('p', 'No stored differential row contains this basis element.', 'small-note'));
    else {
      for (const source of sources) into.append(formula(source));
      into.append(element('p', 'Each full row is a boundary. A single term in such a row need not be a boundary by itself.', 'small-note'));
    }
    renderRecords(id);
  }
  const edgeLayer = document.getElementById('selected-edges');
  const centers = new Map();
  if (edgeLayer) {
    for (const dot of document.querySelectorAll('[data-basis-id]')) {
      const ring = dot.querySelector('.selection-ring');
      centers.set(dot.dataset.basisId, [Number(ring.getAttribute('cx')), Number(ring.getAttribute('cy'))]);
    }
  }
  function drawIncidentArrows(id) {
    if (!edgeLayer) return;
    const ns = 'http://www.w3.org/2000/svg';
    const lines = document.createDocumentFragment();
    function draw(source, target, coefficient) {
      if (!centers.has(source) || !centers.has(target)) return;
      const [x1, y1] = centers.get(source);
      const [x2, y2] = centers.get(target);
      const line = document.createElementNS(ns, 'line');
      for (const [key, value] of Object.entries({x1, y1: y1-7, x2, y2: y2+10,
           stroke:'#8e9aa8', 'stroke-width':1.5, 'marker-end':'url(#arrow)'})) line.setAttribute(key, value);
      const label = document.createElementNS(ns, 'title');
      label.textContent = `d(${source}) contains ${coefficient}*${target}`;
      line.append(label);
      lines.append(line);
    }
    const out = outgoing.get(id);
    for (const term of out?.row.terms || []) {
      if (isNonzero(term)) draw(id, basisId(out.targetS,term.index), term.coefficient);
    }
    for (const item of incoming.get(id) || []) {
      const term = item.row.terms.find(term => term.index === basis.get(id).b.index && isNonzero(term));
      if (term) draw(basisId(item.s,item.row.source_index), id, term.coefficient);
    }
    edgeLayer.replaceChildren(lines);
  }
  function selectBasis(id, reveal=false) {
    if (e2 ? !classes.has(id) : !basis.has(id)) return;
    if (e2) renderClass(id);
    else renderPrimitive(id);
    drawIncidentArrows(id);
    for (const dot of document.querySelectorAll('[data-basis-id]')) {
      dot.setAttribute('aria-pressed', String(dot.dataset.basisId === id));
    }
    picker.value = id;
    try { history.replaceState(null, '', '#'+id); } catch (_) { /* file URLs may restrict history */ }
    if (reveal) {
      const dot = [...document.querySelectorAll('[data-basis-id]')].find(node => node.dataset.basisId === id);
      if (dot) dot.scrollIntoView({block: 'nearest', inline: 'nearest'});
    }
    details.dataset.selectedBasis = id;
    details.scrollTop = 0;
  }
  for (const [id, {group, factor}] of classes) {
    const label = factor?.familiar_name?.label || factor?.cochain_label || (factor ? id : 'Unresolved');
    const option = element('option', `${label} (stem ${group.stem}, s=${group.s})`);
    option.value = id;
    picker.append(option);
  }
  for (const degree of e2 ? [] : data.cochains) {
    const group = element('optgroup');
    group.label = `C^${degree.s}` + (degree.s > data.bounds.report_s_max ? ' (context)' : '');
    for (const b of degree.basis) {
      const option = element('option', `${basisId(degree.s,b.index)}: ${fullNotation({s:degree.s,b})}`);
      option.value = basisId(degree.s,b.index);
      group.append(option);
    }
    picker.append(group);
  }
  picker.addEventListener('change', () => selectBasis(picker.value, true));
  for (const dot of document.querySelectorAll('[data-basis-id]')) {
    dot.addEventListener('click', () => selectBasis(dot.dataset.basisId));
    dot.addEventListener('keydown', event => {
      if (event.key === 'Enter' || event.key === ' ') {
        event.preventDefault();
        selectBasis(dot.dataset.basisId);
      }
    });
  }
  window.addEventListener('hashchange', () => selectBasis(location.hash.slice(1), true));
  if (location.hash) selectBasis(location.hash.slice(1), true);
})();
'''


def chart_html(data, legend, summary, e2=None, familiar_names=None):
    # JSON lives in an inert script element and is parsed locally. Escaping '<'
    # prevents a label such as '</script>' from terminating that element.
    if e2 is None:
        payload = {**data, "familiar_names": familiar_names or {}}
        title = PRIMITIVE_TITLE
        if "slice_t" in data:
            title += f" · t = {data['slice_t']}"
        intro = ("Dots are primitive cochain basis elements. Green dots pass the outgoing differential check "
                 "at the recorded precision; they can still be boundaries. "
                 "The notation v_I[s-g] means η_R(v_I)[s-g].")
        help_text = "Click a dot for details. Hover on an arrow for its exact coefficient."
        if data.get("selected_arrows"):
            help_text = "Select a cochain to draw its incoming and outgoing differential terms. Hover on an arrow for its coefficient."
        files = ('<a href="complex.txt">Readable complex</a> · <a href="complex.tex">LaTeX report</a> · '
                 '<a href="complex.json">Primitive data</a> · <a href="primitive-complex.svg">SVG</a>')
        if familiar_names is not None:
            files = '<a href="anss-e2.html">Open additive ANSS E₂ →</a> · ' + files
        if "slice_t" in data:
            files = '<a href="chart.html">All internal degrees</a> · ' + files
        select = "Choose a primitive cochain"
        initial = ("Its notation, differential, incoming rows, and verification status will stay here. "
                   "A familiar Ext name is shown only if the cochain represents that class.")
        footer = ("The arrows are terms of the primitive cochain differential used to compute Ext. "
                  "They are not differentials on the Adams–Novikov E₂ page.")
    else:
        referenced = defaultdict(set)
        for group in e2["groups"]:
            for factor in group["factors"]:
                referenced[group["s"]].update(term["index"] for term in factor["representative"])
                if factor["boundary_preimage"]:
                    referenced[group["s"]-1].update(term["index"] for term in factor["boundary_preimage"])
        notation_fields = ("index", "gen_pos", "monomial_exponents")
        notation = [{"s": degree["s"], "basis": [
            {key: basis[key] for key in notation_fields} for basis in degree["basis"]
            if basis["index"] in referenced[degree["s"]]
        ]} for degree in data["cochains"] if degree["s"] in referenced]
        payload = {"bounds": data["bounds"], "cochains": notation, "differentials": [], "anss_e2": e2}
        title = ANSS_TITLE
        intro = ("Cohomology of the primitive cochain complex in the reported range. Each dot generates "
                 "one additive summand; familiar product labels do not imply a complete product calculation.")
        help_text = "Click a dot for its order, cocycle and boundary witness."
        files = ('<a href="chart.html">← Open primitive cochain complex</a> · '
                 '<a href="anss-e2.json">Additive data</a> · <a href="anss-e2.svg">SVG</a>')
        select = "Choose an E₂ generator or unresolved bidegree"
        initial = "Each cocycle term links back to its dot on the primitive chart."
        footer = ("Certification uses the saved exact-resolution model and the checked modular matrices. "
                  "Blank bidegrees in the reported range are zero; question marks are unresolved. "
                  "Coordinates outside the reported internal degree and filtration bounds are not computed.")
    embedded = json.dumps(payload, ensure_ascii=False, separators=(',', ':'))
    for literal, encoded in (('<', r'\u003c'), ('>', r'\u003e'), ('&', r'\u0026'),
                             ('\u2028', r'\u2028'), ('\u2029', r'\u2029')):
        embedded = embedded.replace(literal, encoded)
    template = Template('''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>$title</title>
<style>
*{box-sizing:border-box}body{font:15px/1.5 system-ui,sans-serif;color:#253547;background:#f4f6f7;margin:0;padding:24px}
main{max-width:1640px;margin:auto}h1{font-size:26px;margin:0 0 10px}h2{font-size:20px;margin:0 0 12px}h3{font-size:14px;margin:0 0 8px}h4{font-size:13px;margin:0 0 8px}
p{margin:8px 0}.note,.small-note{color:#566472}.small-note{font-size:12px;line-height:1.5}.intro{max-width:1100px}.run-summary{font-size:13px}
a{color:#075b91}.files{background:white;border:1px solid #dbe1e5;border-radius:9px;padding:12px 16px;margin:16px 0}.legend{display:flex;gap:8px 24px;flex-wrap:wrap;padding:0;margin:8px 0 0;list-style:none;font-size:13px}
.workspace{--panel-width:360px;display:grid;grid-template-columns:minmax(0,1fr) 18px var(--panel-width);align-items:start}.chart-area{min-width:0;background:white;border:1px solid #dbe1e5;border-radius:9px;overflow:hidden}.chart{overflow:auto;max-height:72vh;min-height:220px;min-width:0;overscroll-behavior:contain}.chart svg{display:block;max-width:none}.chart-tools{display:flex;align-items:center;gap:7px;flex-wrap:wrap;border-bottom:1px solid #dbe1e5;background:#f9fbfc;padding:9px 12px}.chart-tools button{font:inherit;font-size:13px;line-height:1.5;color:#253547;background:white;border:1px solid #bdcad4;border-radius:5px;padding:4px 10px;cursor:pointer}.chart-tools button:hover{background:#eaf2f8}.chart-tools button:focus-visible{outline:2px solid #377bab;outline-offset:2px}.chart-tools button:disabled{opacity:.4;cursor:default}.zoom-label{font-size:12px;min-width:42px;text-align:center;font-variant-numeric:tabular-nums}.chart-help{font-size:11px;color:#627080}.panel-divider{align-self:stretch;min-height:160px;cursor:col-resize;touch-action:none;position:relative;outline:none}.panel-divider:before{content:"";position:absolute;top:12px;bottom:12px;width:4px;left:7px;border-radius:4px;background:#cbd5df}.panel-divider:hover:before,.panel-divider:focus-visible:before,.workspace[data-resizing="true"] .panel-divider:before{background:#377bab}.workspace[data-resizing="true"]{cursor:col-resize;user-select:none}
.sidebar{position:sticky;top:18px;background:white;border:1px solid #dbe1e5;border-radius:9px;padding:18px;max-height:calc(100vh - 36px);overflow:auto;overflow-wrap:anywhere}
.sidebar-label{font-size:11px;letter-spacing:.12em;text-transform:uppercase;color:#62758a;font-weight:650;margin-bottom:5px}.sidebar select{width:100%;font:inherit;font-size:12px;padding:8px;border:1px solid #cbd5df;border-radius:5px;background:#fff;margin-bottom:16px}
.basis-dot{cursor:pointer;outline:none}.basis-dot:hover .selection-ring{opacity:.5}.basis-dot[aria-pressed="true"] .selection-ring,.basis-dot:focus .selection-ring{opacity:1}
.notation{background:#f2f6f9;border-radius:5px;padding:10px 12px;margin-bottom:12px}.full-notation{font:17px/1.5 ui-monospace,SFMono-Regular,Consolas,monospace;color:#153c62}
.facts{display:grid;grid-template-columns:115px minmax(0,1fr);gap:7px 10px;font-size:12px;margin:12px 0}.facts dt{color:#627080}.facts dd{margin:0}
.formula{font:13px/1.85 ui-monospace,SFMono-Regular,Consolas,monospace;margin:7px 0;overflow-wrap:anywhere}.basis-link{font:inherit;color:#075b91;background:#eef4f8;border:0;border-radius:3px;padding:1px 3px;cursor:pointer}.basis-link:hover,.basis-link:focus{background:#d8e8f5;outline:1px solid #7ca4c9}.basis-link:disabled{color:inherit;background:none;cursor:default}
.cochain-arguments{display:block;background:#f2f6f9;padding:8px;border-radius:4px;overflow-wrap:anywhere;user-select:all;font:12px/1.55 ui-monospace,SFMono-Regular,Consolas,monospace}.detail-section h4{font-size:12px;margin:10px 0 4px}
.detail-section{border-top:1px solid #e3e8ec;margin-top:16px;padding-top:14px}.status{font-weight:650;font-size:13px}.status.cycle_mod_precision{color:#287b59}.status.noncycle{color:#b33e45}.status.truncated_noncycle{color:#9b650c}.status.unknown_missing_differential{color:#727783}
.context-note{background:#f4f0df;padding:8px;border-radius:4px;font-size:12px}.check-note{padding:2px 0}.table-records{border-top:1px solid #e3e8ec;margin-top:16px;padding-top:14px;font-size:13px}.table-records summary{cursor:pointer;font-weight:650}.record-card{background:#f7f9fa;border-radius:5px;padding:10px;margin:10px 0}.record-card .formula{font-size:12px}
@media(max-width:800px){body{padding:14px}.workspace{grid-template-columns:minmax(0,1fr);gap:16px}.panel-divider{display:none}.sidebar{position:static;max-height:none}.facts{grid-template-columns:125px minmax(0,1fr)}}
</style></head><body><main>
<h1>$title</h1>
<p class="intro">$intro</p>
<p class="note run-summary">$summary</p>
<p class="note">$help_text Enter or Space selects a focused dot. Drag the divider to adjust the details width.</p>
<section class="files">$files · <a href="../manifest.json">Run manifest</a><ul class="legend">$legend</ul></section>
<div id="chart-workspace" class="workspace">
<section class="chart-area" aria-label="$title">
<div class="chart-tools" role="group" aria-label="Chart zoom controls">
<button id="zoom-out" type="button" aria-label="Zoom out" title="Zoom out">−</button><output id="zoom-label" class="zoom-label" aria-live="polite">100%</output><button id="zoom-in" type="button" aria-label="Zoom in" title="Zoom in">+</button>
<button id="zoom-reset" type="button" title="Reset zoom to 100 percent">100%</button><button id="zoom-fit" type="button" title="Fit the full chart width in the visible area">Fit width</button><span class="chart-help">Scroll to move around the chart.</span>
</div><div id="chart-viewport" class="chart" tabindex="0" aria-label="Scrollable chart">$chart</div></section>
<div id="panel-divider" class="panel-divider" role="separator" tabindex="0" aria-label="Resize details panel" aria-orientation="vertical" aria-controls="dot-details" aria-valuemin="280" aria-valuemax="760" aria-valuenow="360" title="Drag to resize; Left/Right arrows adjust width, Home/End choose limits. Double-click to reset."></div>
<aside id="dot-details" class="sidebar" aria-label="Selected dot">
<div class="sidebar-label">Dot details</div><h2 id="selected-dot-title">Select a dot</h2>
<label class="small-note" for="basis-picker">$select</label><select id="basis-picker"><option value="">Select a dot…</option></select>
<div id="selected-dot-content" aria-live="polite"><p>Click a dot on the chart. $initial</p></div>
</aside></div>
<p class="note small-note">$footer</p>
''')
    return (template.substitute(summary=escape(summary), legend=legend,
                                title=escape(title), intro=escape(intro), help_text=escape(help_text),
                                files=files, select=escape(select), initial=escape(initial), footer=escape(footer),
                                chart=chart_svg(data, interactive=True, e2=e2))
            + '<script type="application/json" id="chart-data">' + embedded + '</script>'
            + '<script>' + CHART_SCRIPT + '</script></main></body></html>')


def write_complex_reports(data, output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    # A sequence of short paragraphs can wrap in LaTeX, unlike a large verbatim block.
    preamble = [r"\documentclass[10pt]{article}", r"\usepackage[T1]{fontenc}",
                r"\usepackage[margin=18mm]{geometry}", r"\usepackage{microtype}",
                r"\usepackage{hyperref}", r"\setlength{\parindent}{0pt}",
                r"\setlength{\parskip}{4pt}", r"\emergencystretch=3em", r"\sloppy", r"\begin{document}"]
    with (output/"complex.txt").open("w", encoding="utf-8") as plain, (output/"complex.tex").open("w", encoding="utf-8") as tex:
        tex.write("\n".join(preamble) + "\n")
        for line in iter_report_lines(data):
            plain.write(line + "\n")
            if not line or (line[0] in "=-" and line == line[0] * len(line)):
                continue
            if line.startswith("Primitive cochain basis") or line in ("Primitive differentials", "Coefficient Bockstein table records", "Verification"):
                paragraph = r"\subsection*{" + tex_escape(line) + "}"
            elif line.startswith("BP at p=3:"):
                paragraph = r"{\Large\bfseries " + tex_escape(line) + r"}\par"
            else:
                paragraph = tex_escape(line.strip()) + r"\par"
            tex.write(paragraph + "\n")
        tex.write(r"\end{document}" + "\n")


def generate_reports(data, output, familiar_names=None):
    write_complex_reports(data, output)
    return generate_chart(data, output, familiar_names)


def generate_chart(data, output, familiar_names=None):
    """Refresh only the two chart files, leaving mathematical reports untouched."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    (output/"primitive-complex.svg").write_text(chart_svg(data)+"\n", encoding="utf-8")
    counts = Counter(b["cycle_check"]["status"] for d in data["cochains"] for b in d["basis"] if d["s"] <= data["bounds"]["report_s_max"])
    legend = "".join(f'<li><span style="color:{COLORS.get(status,"#727783")}">●</span> {escape(STATUS_LABELS.get(status,status))}: {count}</li>' for status,count in sorted(counts.items()))
    bounds = data["bounds"]
    summary = (f"Internal t ≤ {bounds['max_internal_degree']}; displayed s ≤ {bounds['report_s_max']}; "
               f"stored resolution length {bounds['resolution_length']}; verification modulo 3^{bounds['known_digits']}; "
               f"Bockstein cutoffs ({bounds['bockstein_cutoff_mode']}): {bounds['bockstein_cutoffs']}.")
    (output/"chart.html").write_text(chart_html(data,legend,summary,familiar_names=familiar_names)+"\n", encoding="utf-8")
    return counts


def generate_e2_chart(data, e2, output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    (output/"anss-e2.json").write_text(json.dumps(e2,ensure_ascii=False,indent=2)+"\n", encoding="utf-8")
    (output/"anss-e2.svg").write_text(chart_svg(data,e2=e2)+"\n", encoding="utf-8")
    counts = e2["summary"]
    bounds = data["bounds"]
    summary = (f"Internal t ≤ {bounds['max_internal_degree']}; filtration s ≤ {bounds['report_s_max']}. "
               f"{counts['plotted_summands']} summands; {counts['unresolved_bidegrees']} unresolved bidegrees. "
               f"Input matrices checked modulo 3^{bounds['known_digits']}.")
    legend = ('<li><span style="color:#287b59">●</span> Free unit</li>'
              '<li><span style="color:#3c549d">●</span> Finite cyclic summand</li>'
              '<li><span style="color:#9b650c">?</span> Unresolved bidegree</li>')
    (output/"anss-e2.html").write_text(chart_html(data,legend,summary,e2=e2)+"\n", encoding="utf-8")


def prepare_e2(data, input_sha256):
    from bp3_cohomology import cohomology_data
    from bp3_greek_names import chart_familiar_names

    e2 = cohomology_data(data)
    e2["source"] = {"file": "complex.json", "sha256": input_sha256}
    primitive_names, factor_names = chart_familiar_names(data, e2)
    basis = {(block["s"], item["index"]): item for block in data["cochains"] for item in block["basis"]}
    for group in e2["groups"]:
        for factor in group["factors"]:
            if factor["id"] in factor_names:
                factor["familiar_name"] = factor_names[factor["id"]]
            for terms, digits in ((factor["representative"], factor["cycle_known_digits"]),
                                  (factor["boundary_preimage"], factor["representative_digits"])):
                for term in terms or ():
                    display = coefficient_notation(int(term["coefficient"]), digits)
                    if display != term["coefficient"]:
                        term["display_coefficient"] = display
            factored = factored_notation(factor["representative"], factor["cycle_known_digits"])
            if factored:
                factor["factored_representative"] = factored
            if "familiar_name" not in factor and len(factor["representative"]) == 1:
                term, = factor["representative"]
                s = group["s"]
                notation = basis_notation(s, basis[s, term["index"]])
                coefficient = term.get("display_coefficient", term["coefficient"])
                prefix = {"1": "", "-1": "−"}.get(coefficient, coefficient.replace("-", "−") + "·")
                factor["cochain_label"] = f"cl({prefix}{notation})"
    return e2, primitive_names
