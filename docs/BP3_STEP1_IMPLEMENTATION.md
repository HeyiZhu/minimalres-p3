# Step 1: bounded primitive complexes and verification

Updated December 2026

This note explains the checked interface added before the additive reducer
and BP Yoneda lift. The mathematical development plan is in
[BP3_YONEDA_PIPELINE.md](BP3_YONEDA_PIPELINE.md), with a parallel
[TeX version](BP3_YONEDA_PIPELINE.tex).

The useful unit of work is one **run folder**, containing the inputs,
native computation, checked export, readable reports, and provenance.
This note focuses on `chart.html`, the primitive complex. The same run also
generates `anss-e2.html` and `anss-e2.json` for additive cohomology.
Neither a primitive basis element nor an untagged filtered representative
is automatically an Ext generator.

## Build and run

From the repository root:

```sh
cmake -S . -B build-p3/bp3-baseline -DCMAKE_BUILD_TYPE=Release
cmake --build build-p3/bp3-baseline -j 4
(cd build-p3/bp3-baseline && ctest --output-on-failure)

python3 scripts/run_bp3_range.py \
  --bin-dir build-p3/bp3-baseline \
  --output-dir output/bp3-runs/t16-s2-c2 \
  --max-degree 16 --max-s 2 \
  --bockstein-cutoff 2 --known-digits 40
```

Choose a fresh output directory for each experiment. The runner invokes
the native programs without shell interpolation and retains their logs.
It needs only the Python standard library; the native build still needs
the existing C++/GMP dependencies. TeX compilation is optional when reading
the generated text or browser chart.

To open a newly generated chart explicitly in Google Chrome, append
`--open-browser chrome` to the run command. This bypasses the operating
system's `.html` file association. A browser-launch error is reported
separately and does not invalidate a successful mathematical computation.

To update an existing run's chart and open it in Chrome without rerunning
the resolution:

```sh
python3 scripts/view_bp3_run.py output/bp3-runs/t16-s2-c2 --browser chrome
```

Use `--browser none` to refresh without launching a browser. The refresh
verifies the computation-file hashes, refreshes the primitive and additive
charts, and regenerates the additive JSON when needed. The manifest records
refresh provenance. Raw data, `complex.json` and the original computation
checks stay in place. Keep a copy of the additive JSON alongside a product
CSV if you plan to refresh using a different version of the code.

## Recorded bounds and their meanings

| Parameter | Meaning |
| --- | --- |
| `--max-degree T` | Maximum full internal BP degree, not stable stem |
| `--max-s S` | Highest cohomological degree requested in the report/chart |
| `--resolution-length L` | Stored resolution extends through `C^L`; outgoing maps exist only for `s < L` |
| `--bockstein-cutoff C` | Constant coefficient-filtration cutoff for the inspected tables; independent of `L` |
| `--known-digits N` | Precision at which the checks and exported coefficients are interpreted |

Without an explicit length, the runner uses `L = max(2, S+1)` and computes
the residue-field model one step farther, through `L+1`. Thus the default
reporting range has an outgoing map at its top degree. An explicit shorter
stored range can expose the missing-map status instead.

Without `--bockstein-cutoff`, the inspector uses the historical per-map
budget `c_s = L-s-1` for `C^s -> C^(s+1)`. With the option, it recomputes
the inspected coefficient Bockstein tables using the specified constant
budget. It does not change the saved primitive matrices. Each inspected
budget must be less than `N`; candidates at or beyond unavailable
coefficient precision cannot supply a justified extra filtration digit.

The cutoff is **inclusive and absolute**: the coefficient Bockstein
filtration of a term `a*p{s}_i` is `valuation_3(a)`. A table budget `C`
considers candidates `3^a*p{s}_i` for `0 <= a <= C`. During filtered
reduction, a residual whose coefficients all have valuation greater than
`C` is treated as zero for that calculation. Its actual residual is still
retained and checked by the inspector at precision `N`. For example,
`27*q` lies above cutoff 2 but remains nonzero modulo `3^40`.

This makes the otherwise unbounded degree-zero 3-towers manageable:
neither internal degree nor cohomological degree bounds the powers of 3.
The cutoff is not simply a maximum Bockstein differential-page number.
A filtered link from valuation `a` to valuation `a+r` needs target
valuation `a+r <= C` to be visible within that budget. Increasing `C`
requests more filtered work; it does not certify that an untagged vector
is an exact cycle or that an Ext torsion order has been determined.

The runner never infers `L` from `C`. It first selects `L` from
`--resolution-length` or `max(2,S+1)`, then the inspector uses the requested
`C` on the resulting complex. The native `mr_BP` stage still builds its
own legacy tables with budgets `L-s-1`, regardless of an inspection
override. Thus `T`, `S`/`L`, `C`, and `N` are distinct bounds.

Native storage arithmetic remains modulo `3^40`. Choosing a smaller `N`
asks for a lower-precision check/export of those data; it does not replace
the underlying arithmetic implementation or regenerate exact integers.
The CLI packing limit `T <= 511` is a representation limit, not a statement
that every such computation has been mathematically validated. The
current native resolution-length limit remains `L <= 39`.

## A practical larger range

For a first degree-50 experiment, use `S=6`, `C=6`, `N=40`:

```sh
python3 scripts/run_bp3_range.py \
  --bin-dir build-p3/bp3-baseline \
  --output-dir output/bp3-runs/t50-s6-c6 \
  --max-degree 50 --max-s 6 \
  --bockstein-cutoff 6 --known-digits 40 \
  --timeout 300 --open-browser chrome
```

This stores through `L=7` and computes the residue-field model through 8,
so the chart's top row has an outgoing map. The timeout is a per-native-
command limit, not an estimate of total runtime. A nearby `T=48,S=6,C=6`
smoke run on this workspace passed the modular checks with 194 displayed
basis elements in under a second of native computation. Runtime depends
on the machine, build, and bounds; this is evidence for a manageable first
run, not a complexity guarantee or an Ext classification.

All BP internal degrees here are multiples of four, so `T=50` has the
same degree support through 48. Since `|v_2|=16`, it permits coefficient
monomials involving `v_2`, `v_2^2`, and `v_2^3` when the remaining
cogenerator degree fits. The coefficient `v_3` first occurs at degree 52
and is excluded. In the degree-48 smoke run, `v_2`-labelled coordinates
occur through `s=5`; the smallest cogenerator degree at `s=6` is 36, so
its `v_2` multiple first fits at `T=52`. Increasing `S` alone does not
create room for a monomial that exceeds the internal-degree bound. These
monomials are cochain coordinates, not a claim of `v_2` multiplication
on Ext.

## C++ verification interface

`p3_verification.h` and `p3_verification.cpp` provide a bounds object and a
cycle-check operation on the sparse vectors and primitive matrices already
used by `BPComplex`. This layer retains the actual differential residual,
independently of the filtration stopping convention in `SS.h`.

The main public types are `p3::Bounds`, `p3::SparseVector`,
`p3::Differential`, and `p3::BoundedPrimitiveComplex`. The constructor
`Bounds(T, L, N, C, S)` accepts `C=-1` for the legacy cutoff and `S=-1`
for reporting the entire stored range. In the checked view,
`differentials[s]` denotes `C^s -> C^(s+1)`; this differs from the legacy
`BPComplex::Maps[i]` target-degree indexing. The inspector performs that
conversion explicitly.

`verify_cycle(s, vector)` checks at the view's known precision. An optional
smaller precision can be supplied; it can never exceed the recorded one.
`verify_chain()` checks every available composition without discarding a
nonzero tail merely because it exceeds the filtration cutoff.

The cycle-check results are:

| Status | Interpretation |
| --- | --- |
| `cycle_mod_precision` | The outgoing map is available and its value is zero modulo `3^N` |
| `noncycle` | A nonzero differential is visible within the chosen filtration budget |
| `truncated_noncycle` | The differential is nonzero modulo `3^N`, but its least coefficient valuation exceeds the filtration budget |
| `unknown_missing_differential` | The outgoing map has not been stored; no cycle conclusion is made |

The result records `known_digits`, the applicable cutoff, the sparse
residual, and its minimum valuation when nonzero. Invalid indices,
incompatible internal degrees, or invalid bounds are errors, rather than
alternate names for zero.

No status in this interface asserts an exact integral cycle, a nonzero
Ext class, a minimal torsion exponent, or completeness of a cohomology
bidegree. In particular, reducing the verification precision may make a
previously visible residual disappear; the returned precision remains
part of the conclusion. Homology of a complex reduced modulo `3^N` must
not silently be identified with the integral Ext group.

## Native inspector and exported data

The new `bp3_inspect` executable runs inside a native computation directory.
It reads the saved cofree resolution and reconstructs the primitive maps
through the existing `eta_R(v^e)` implementation. It compares those maps
with the saved `BPcpx` matrices, checks indices and internal degrees, and
checks every available composable pair modulo the stated precision.

It also builds coefficient Bockstein tables for the inspection cutoff and
checks the stored full vectors against the outgoing primitive maps. A
tagged record stores a preimage in degree `s-1` and its boundary in degree
`s`. An untagged record stores a filtered candidate in degree `s`. These
two uses of `full_cycle` must not be confused. The table's differential
length remains information from the filtered calculation, not a newly
certified exact torsion-order field.

The machine-readable export contains bounds, primitive bases and their
degrees, sparse differentials, Bockstein records, residuals, and
verification metadata. Integer coefficients are decimal **strings**, so
values near `3^40` survive JSON and browser tooling without floating-point
rounding. Sparse matrix rows are indexed by source basis position; each
term names a target basis position. Displayed coefficients are balanced
representatives at the stated precision.

The existing `mr_BP` program and binary formats remain compatible. Its raw
table files still use the legacy cutoff policy. The inspector's JSON and
reports carry the independently selected policy; the manifest distinguishes
the native generation settings from the inspection settings.

## Read the outputs in this order

1. **Manifest:** requested/effective bounds, commands, verification scope,
   and hashes of the data, executables, and relevant sources.
2. **Primitive-complex chart:** basis vectors at `(t-s, s)`, with their
   statuses and actual differential arrows. Several basis vectors can
   occupy the same bidegree. They must remain distinguishable.
3. **Text or TeX report:** bases, differential formulas, and the checked
   Bockstein vectors with residuals. Stored context outside the requested
   reporting range is labelled as context.
4. **JSON:** exact sparse coefficients and checks for independent analysis.
5. **Raw data and logs:** the original native files and computation output.

Both charts open without a web server. Keep the reports folder together,
especially for a large calculation whose overview links to degree pages.

Click a dot to retain its details in the right-hand column. The panel gives
its full cofree notation, bidegree, coefficient monomial, base cogenerator,
outgoing differential, incoming differential rows, precision, and cutoff.
It also lists relevant Bockstein records under an expandable section.
Buttons navigate to other basis elements, including stored context outside
the displayed range. Enter/Space selects a focused dot; hovering another
dot does not replace the selection. The selected identifier is retained in
the page URL hash. On a narrow screen the panel appears below the chart.

Use the chart's minus/plus controls to zoom only the chart, **100%** to
restore its natural size, or **Fit width** to fit the current chart column.
The chart has its own scrollable viewport; zoom does not change dot
coordinates, coefficients, or the details panel. Drag the divider between
the chart and details to adjust the panel width. With the divider focused,
Left/Right adjusts it and Home/End selects a width limit. On narrow screens
the divider is hidden and the details panel is stacked below the chart.

## Interpreting the dot labels

`p{s}_i` identifies primitive basis index `i` in `C^s`. It is distinct from
`[s-n]`, where `n` is the zero-based cofree cogenerator index in the chosen
module `X_s` for `I^s = Gamma tensor_A X_s`. The short chart label `[n]`
suppresses `s`. It does not mean the nth Ext generator.

For the retained degree-16 example:

| Identifier | Full notation | Internal degree | Differential |
| --- | --- | --- | --- |
| `p1_0` | `[1-0]` | 4 | 0 |
| `p1_2` | `v_1^2[1-0]` | 12 | `9*p2_0` |
| `p1_4` | `[1-1]` | 12 | `-3*p2_0` |

Thus `p1_2` and `p1_4` are `e` and `f` in the additive write-up. Residuals
are the values of the primitive cochain differential, which computes ANSS
`E_2`; these arrows are not ANSS differentials on that page. A `v`-monomial
is a cochain coordinate realized by `eta_R`, not multiplication by an Ext
class. In particular `d(v_1)=3*p1_0`, so `v_1` is not a scalar class in
`Ext^0`. The primitive differential is linear over `Z_(3)`, not over the
formal `BP_*` coefficients in these coordinates.

With `--max-s 2`, the default stored length is `L=3`. Specifying
`--bockstein-cutoff 2` gives the constant budgets `[2,2,2]`. Omitting that
option instead gives legacy budgets `[2,1,0]`, by `c_s=L-s-1`.

## Tests that distinguish the relevant failure modes

The C++ suite uses the exact small test complex

\[
db=9e+27f,\qquad de=9q,\qquad df=-3q.
\]

It checks that `e-6f` has residual `27q` and is truncated at cutoff 2,
becomes a visible noncycle at cutoff 3, and that `e+3f` is a cycle modulo
the stated precision. At precision 3, `27q` disappears, but the result
still says only `cycle_mod_precision` with three digits. Missing outgoing
maps, invalid indices, mixed-degree vectors, and invalid bounds are tested
separately.

The Python suite exercises real fresh native data and the reports. It
compares inspection cutoffs on the same primitive maps, checks a missing
top differential, and retains reproducible output. The original arithmetic
and fresh-sphere baseline tests remain part of CTest.

The CTest entry `bp3_range_workflow` invokes
`tests/test_bp3_range.py` with the native executable directory. It also
checks refusal to overwrite existing runs, retained failure logs/manifests,
TeX/HTML escaping, degree-zero input, and rejection of malformed saved
generator/resolution/primitive files. Run only the configurable-workflow
suite with:

```sh
python3 tests/test_bp3_range.py \
  --bin-dir build-p3/bp3-baseline \
  --output-parent build-p3/bp3-baseline/Testing/p3-step1-runs
```

The Python tests also check safe embedding of chart data, lossless integer
coefficient strings, rendering-only refresh provenance, explicit Chrome
selection, and isolation of browser-launch errors from computation status.
A dependency-free optional JavaScript interaction test executes the
generated page's actual inline script in a minimal DOM (Node is needed
only for this test):

```sh
node tests/bp3_chart_interaction_test.cjs \
  output/bp3-runs/t16-s2-c2/reports/chart.html
```

Use the degree-16, `s<=2`, cutoff-2 example for that smoke test. It checks
click/keyboard selection, persistence, navigation, context, and exact
coefficient strings, along with zoom and panel resizing. This program test
does not replace visual review in the browser.

## Using the exported maps in Step 2

The [local cycle and relation reducer](../LOCAL_BUILD.md#local-cycle-and-relation-reducer)
reads the checked export and recomputes residuals from the primitive maps.
It uses unit-scaled cancellation to construct cycles and retains boundary
witnesses for relations at its declared precision. Step 1 records the
original filtered representatives and their nonzero tails.
