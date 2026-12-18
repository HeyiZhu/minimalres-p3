#!/usr/bin/env node
'use strict';

// Execute the generated chart's real inline JavaScript against a minimal DOM.
// This tests selection and navigation without launching a browser. It does not
// replace visual layout/accessibility review in an actual browser.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');

const filename = process.argv[2];
if (!filename) {
  console.error('usage: node tests/bp3_chart_interaction_test.cjs PATH/TO/chart.html');
  process.exit(2);
}
const html = fs.readFileSync(filename, 'utf8');
const dataMatch = html.match(/<script type="application\/json" id="chart-data">([\s\S]*?)<\/script>/);
const scriptMatch = html.match(/<script>([\s\S]*?)<\/script>/);
assert.ok(dataMatch && scriptMatch, 'chart data and interaction script must be embedded locally');
const data = JSON.parse(dataMatch[1]);

class Element {
  constructor(tag) {
    this.tagName = tag;
    this.children = [];
    this.dataset = {};
    this.attributes = {};
    this.events = new Map();
    this.className = '';
    this.disabled = false;
    this.revealed = false;
    this.style = {setProperty(name, value) { this[name] = value; }};
    this.clientWidth = 600;
    this.clientHeight = 400;
    this.scrollLeft = 0;
    this.scrollTop = 0;
    this.capturedPointer = null;
  }
  set textContent(value) { this.children = [String(value)]; }
  get textContent() {
    return this.children.map(child => typeof child === 'string' ? child : child.textContent).join('');
  }
  append(...children) { this.children.push(...children); }
  replaceChildren(...children) { this.children = children; }
  setAttribute(name, value) { this.attributes[name] = String(value); }
  getAttribute(name) { return this.attributes[name]; }
  addEventListener(name, action) {
    if (!this.events.has(name)) this.events.set(name, []);
    this.events.get(name).push(action);
  }
  dispatch(name, values) {
    const event = {prevented: false, preventDefault() { this.prevented = true; },
      ...(typeof values === 'string' ? {key: values} : values)};
    if (!this.disabled) for (const action of this.events.get(name) || []) action(event);
    return event;
  }
  scrollIntoView() { this.revealed = true; }
  setPointerCapture(pointer) { this.capturedPointer = pointer; }
  hasPointerCapture(pointer) { return this.capturedPointer === pointer; }
  releasePointerCapture() { this.capturedPointer = null; }
}

function boot(chartData) {
  const elements = new Map();
  for (const id of ['chart-data', 'dot-details', 'selected-dot-title', 'selected-dot-content', 'basis-picker',
    'chart-viewport', 'chart-canvas', 'chart-workspace', 'panel-divider',
    'zoom-out', 'zoom-in', 'zoom-reset', 'zoom-fit', 'zoom-label']) {
    elements.set(id, new Element(id === 'basis-picker' ? 'select' : 'div'));
  }
  const dimensions = html.match(/<svg id="chart-canvas"[^>]*width="(\d+)" height="(\d+)"/);
  assert.ok(dimensions, 'interactive chart must expose its natural dimensions');
  elements.get('chart-canvas').setAttribute('width', dimensions[1]);
  elements.get('chart-canvas').setAttribute('height', dimensions[2]);
  elements.get('chart-workspace').clientWidth = 1200;
  elements.get('chart-data').textContent = JSON.stringify(chartData);
  elements.get('selected-dot-title').textContent = 'Select a dot';
  const dots = [...html.matchAll(/data-basis-id="([^"]+)"/g)].map(match => {
    const node = new Element('g');
    node.dataset.basisId = match[1];
    node.setAttribute('aria-pressed', 'false');
    return node;
  });
  const location = {hash: ''};
  const windowEvents = new Map();
  const sandbox = {
    document: {
      getElementById: id => elements.get(id),
      createElement: tag => new Element(tag),
      querySelectorAll: selector => {
        assert.equal(selector, '[data-basis-id]');
        return dots;
      }
    },
    location,
    history: {replaceState(_state, _title, hash) { location.hash = hash; }},
    window: {addEventListener(name, action) { windowEvents.set(name, action); }}
  };
  vm.runInNewContext(scriptMatch[1], sandbox, {filename: 'generated-chart-inline.js', timeout: 3000});
  return {elements, dots, location, windowEvents};
}

function descendants(node) {
  return [node, ...node.children.filter(child => typeof child !== 'string').flatMap(descendants)];
}
function dot(ui, id) {
  const result = ui.dots.find(item => item.dataset.basisId === id);
  assert.ok(result, `expected dot ${id}; run this test on the t<=16, s<=2 example`);
  return result;
}
function body(ui) { return ui.elements.get('selected-dot-content').textContent; }
function heading(ui) { return ui.elements.get('selected-dot-title').textContent; }
function follow(ui, id) {
  const link = descendants(ui.elements.get('selected-dot-content')).find(item => item.dataset.targetBasis === id);
  assert.ok(link, `missing navigation link ${id}`);
  link.dispatch('click');
}

const ui = boot(data);
assert.equal(heading(ui), 'Select a dot');
const control = id => ui.elements.get(id);
const canvas = control('chart-canvas');
const viewport = control('chart-viewport');
const divider = control('panel-divider');
const workspace = control('chart-workspace');
assert.equal(control('zoom-label').textContent, '100%');
const width = Number(canvas.getAttribute('width'));
control('zoom-in').dispatch('click');
assert.equal(control('zoom-label').textContent, '125%');
assert.equal(canvas.style.width, `${width*1.25}px`);
assert.equal(viewport.scrollLeft, 75, 'zoom should preserve the horizontal viewport center');
control('zoom-out').dispatch('click');
assert.equal(control('zoom-label').textContent, '100%');
control('zoom-fit').dispatch('click');
assert.equal(control('zoom-label').textContent, `${Math.round(598/width*100)}%`);
assert.equal(canvas.style.width, '598px');
assert.equal(viewport.scrollLeft, 0);
control('zoom-reset').dispatch('click');
assert.equal(control('zoom-label').textContent, '100%');
for (let i=0; i<30; i++) control('zoom-in').dispatch('click');
assert.equal(control('zoom-label').textContent, '300%');
assert.equal(control('zoom-in').disabled, true);
for (let i=0; i<40; i++) control('zoom-out').dispatch('click');
assert.equal(control('zoom-label').textContent, '1%');
assert.equal(control('zoom-out').disabled, true);
control('zoom-reset').dispatch('click');
assert.equal(divider.getAttribute('aria-valuenow'), '360');
assert.ok(divider.dispatch('keydown', 'ArrowLeft').prevented);
assert.equal(workspace.style['--panel-width'], '380px');
divider.dispatch('keydown', {key:'ArrowLeft', shiftKey:true});
assert.equal(workspace.style['--panel-width'], '430px');
divider.dispatch('keydown', 'ArrowRight');
assert.equal(workspace.style['--panel-width'], '410px');
divider.dispatch('keydown', 'Home');
assert.equal(workspace.style['--panel-width'], '280px');
divider.dispatch('keydown', 'End');
assert.equal(workspace.style['--panel-width'], '760px');
divider.dispatch('dblclick');
assert.equal(workspace.style['--panel-width'], '360px');
assert.ok(divider.dispatch('pointerdown', {button:0, pointerId:7, clientX:800}).prevented);
assert.equal(workspace.dataset.resizing, 'true');
divider.dispatch('pointermove', {pointerId:8, clientX:700});
assert.equal(workspace.style['--panel-width'], '360px', 'unrelated pointer must not resize');
divider.dispatch('pointermove', {pointerId:7, clientX:700});
assert.equal(workspace.style['--panel-width'], '460px');
divider.dispatch('pointerup', {pointerId:7});
assert.equal(workspace.dataset.resizing, 'false');
assert.equal(divider.capturedPointer, null);
divider.dispatch('pointermove', {pointerId:7, clientX:600});
assert.equal(workspace.style['--panel-width'], '460px', 'released drag must not resize');
divider.dispatch('pointerdown', {button:0, pointerId:9, clientX:700});
divider.dispatch('pointermove', {pointerId:9, clientX:500});
divider.dispatch('pointercancel', {pointerId:9});
assert.equal(workspace.dataset.resizing, 'false');
workspace.clientWidth = 900;
ui.windowEvents.get('resize')();
assert.equal(workspace.style['--panel-width'], '582px', 'narrower workspace must leave chart space');
assert.equal(divider.getAttribute('aria-valuemax'), '582');

if (data.anss_e2) {
  dot(ui, 'e1_12_0').dispatch('click');
  assert.equal(heading(ui), 'α₃⁄₂');
  assert.match(body(ui), /ℤ\/9/);
  assert.match(body(ui), /v_1\^2\[1-0\] \+ 3·\[1-1\]/);
  assert.match(body(ui), /Annihilator witness/);
  assert.match(body(ui), /Summand IDe1_12_0/);
  assert.ok(descendants(control('selected-dot-content')).some(item => /^chart\.html#p1_/.test(item.href)));
  const degreeTwelve = data.anss_e2.groups.find(group => group.s === 1 && group.internal_t === 12);
  const termOptions = degreeTwelve.factors[0].representative.map(term => `--term p1_${term.index}=${term.coefficient}`);
  assert.ok(termOptions.length > 1);
  const cli = descendants(control('selected-dot-content')).find(item => item.className === 'cochain-arguments');
  assert.equal(cli.textContent, `--s 1 --t 12 ${termOptions.join(' ')}`);
  ui.location.hash = '#e3_16_0';
  ui.windowEvents.get('hashchange')();
  assert.equal(heading(ui), 'α₁·β₁');
  assert.match(body(ui), /Familiar product/);
  assert.match(body(ui), /signed Yoneda lift can return another cocycle/);
  assert.match(body(ui), /ℤ\/3/);
  const changed = structuredClone(data);
  const changedFactor = changed.anss_e2.groups.find(group => group.s === 1 && group.internal_t === 12).factors[0];
  changedFactor.representative[0].coefficient = '6078832729528464400';
  changedFactor.representative[0].display_coefficient = '-1/2';
  const preciseUI = boot(changed);
  dot(preciseUI, 'e1_12_0').dispatch('click');
  assert.match(body(preciseUI), /−1\/2·v_1\^2\[1-0\]/);
  assert.ok(body(preciseUI).includes(`--term p1_${changedFactor.representative[0].index}=6078832729528464400`));
  const unnamed = changed.anss_e2.groups.find(group => group.s === 3 && group.internal_t === 16).factors[0];
  delete unnamed.familiar_name;
  unnamed.cochain_label = 'cl([3-0])';
  const unnamedUI = boot(changed);
  dot(unnamedUI, 'e3_16_0').dispatch('click');
  assert.equal(heading(unnamedUI), 'cl([3-0])');
  assert.match(body(unnamedUI), /Summand IDe3_16_0/);
  changedFactor.factored_representative = {unit: '−5', terms: [
    {index: changedFactor.representative[0].index, coefficient: '1'},
    {index: changedFactor.representative[1].index, coefficient: '-2'}]};
  const factoredUI = boot(changed);
  dot(factoredUI, 'e1_12_0').dispatch('click');
  assert.match(body(factoredUI), /−5·\(v_1\^2\[1-0\] − 2·\[1-1\]\)/);
  assert.ok(body(factoredUI).includes(`--term p1_${changedFactor.representative[0].index}=6078832729528464400`));
  if (data.bounds.max_internal_degree === 186 && data.bounds.known_digits === 40 &&
      data.bounds.report_s_max >= 6) {
    dot(ui, 'e6_52_0').dispatch('click');
    assert.match(body(ui), /−220\/61·v_2\[6-0\] \+ 110\/61·v_1\^2\[6-1\] \+ 715\/244·\[6-2\]/);
    dot(ui, 'e3_32_0').dispatch('click');
    assert.match(body(ui), /\(1 \+ 3\^39\)\/25·\(2·v_2\[3-0\] \+ 7·\[3-2\]\)/);
    dot(ui, 'e5_60_0').dispatch('click');
    assert.match(body(ui), /193\/64·v_2\^2\[5-0\]/);
    assert.match(body(ui), /\(−2039 − 3\^39\)\/7168·\[5-4\]/);
    assert.match(body(ui), /--term p5_14=556797399592104835/);
    if (data.bounds.report_s_max >= 7) {
      dot(ui, 'e7_56_0').dispatch('click');
      assert.match(body(ui), /\(1 − 3\^39\)\/10·\(32·v_2\[7-0\] − 23·\[7-2\]\)/);
    }
  }
  console.log('PASS: additive chart selection, known product, cycle and witness, and primitive links');
  process.exit(0);
}

dot(ui, 'p1_2').dispatch('click');
assert.equal(heading(ui), 'p1_2');
assert.match(body(ui), /v_1\^2\[1-0\]/);
assert.match(body(ui), /Differential residual = 9·p2_0/);
assert.match(body(ui), /full_cycle = p1_2 − 6·p1_4/);
assert.match(body(ui), /Differential residual = 27·p2_0/);
assert.doesNotMatch(body(ui), /Familiar name|Familiar product/);
assert.equal(dot(ui, 'p1_2').getAttribute('aria-pressed'), 'true');
control('zoom-in').dispatch('click');
divider.dispatch('keydown', 'ArrowRight');
assert.equal(heading(ui), 'p1_2', 'zoom and panel resizing must preserve dot selection');
dot(ui, 'p1_4').dispatch('click');
assert.equal(heading(ui), 'p1_4');
assert.match(body(ui), /\[1-1\]/);
assert.match(body(ui), /Differential residual = −3·p2_0/);
assert.equal(dot(ui, 'p1_2').getAttribute('aria-pressed'), 'false');
dot(ui, 'p1_2').dispatch('mouseover');
assert.equal(heading(ui), 'p1_4', 'hover must not replace the persistent selection');
assert.ok(dot(ui, 'p1_2').dispatch('keydown', 'Enter').prevented);
assert.equal(heading(ui), 'p1_2');
assert.ok(dot(ui, 'p1_4').dispatch('keydown', ' ').prevented);
assert.equal(heading(ui), 'p1_4');
dot(ui, 'p1_2').dispatch('click');
follow(ui, 'p1_0');
assert.equal(heading(ui), 'p1_0');
assert.ok(dot(ui, 'p1_0').revealed, 'linked visible basis element should be revealed');
if (data.familiar_names?.p1_0) {
  assert.match(body(ui), /Familiar nameα₁/);
  assert.ok(descendants(control('selected-dot-content')).some(item => item.href === 'anss-e2.html#e1_4_0'));
}
dot(ui, 'p2_1').dispatch('click');
follow(ui, 'p3_0');
assert.equal(heading(ui), 'p3_0');
assert.match(body(ui), /stored context above the displayed chart/);
assert.match(body(ui), /Outgoing differential not recorded/);
ui.location.hash = '#p1_4';
ui.windowEvents.get('hashchange')();
assert.equal(heading(ui), 'p1_4');

// Decimal coefficients must be rendered without a floating-point conversion.
const large = structuredClone(data);
const d1 = large.differentials.find(item => item.source_s === 1);
d1.rows.find(item => item.source_index === 2).terms[0].coefficient = '12157665459056928800';
const preciseUI = boot(large);
dot(preciseUI, 'p1_2').dispatch('click');
assert.ok(body(preciseUI).includes('12157665459056928800·p2_0'));
console.log('PASS: chart zoom, fit, panel drag/keyboard resize, persistent selection, navigation, context, and exact coefficient strings');
