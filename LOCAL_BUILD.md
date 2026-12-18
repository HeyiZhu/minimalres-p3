# Local p=3 build and command reference

For a first run, [build and compute 65 ordered products](README.md#reproduce-65-ordered-products).
The examples below use independent run folders. Generate the desired range
once, then reuse it for the reducer, direct lift, or product table.

| Task | Command | Result |
| --- | --- | --- |
| [Generate a run](#bounded-primitive-complex-reports-and-charts) | `run_bp3_range.py` | Saved resolution, primitive and additive charts, and manifest |
| [Query a cochain](#local-cycle-and-relation-reducer) | `reduce_bp3.py` | Local presentation, coordinates and boundary witness |
| [Apply α₁](#direct-alpha1-products) | `product_bp3.py` | Primitive cochain, optionally reduced with `--reduce` |
| [Multiply all chart generators](#all-ordered-yoneda-products-in-a-chart-range) | `yoneda_products_bp3.py` | Both orders, cochains and class coordinates in the chart basis |

The supported pipeline is `mr_st -> BPtab -> mr_BP`, using **full internal
BP degree** `t`, with `|v_i|=|t_i|=2(3^i-1)`. The first argument is **not**
half of `t`. For instance, `16` includes `v2`, of internal degree 16.

## Build and test

CMake 3.18+, a C++11 compiler, GMP with C++ headers, and Python 3.9+ are required.
Use a POSIX system and a single-configuration generator such as Make or Ninja.
The default build is serial. CMake searches the usual Homebrew GMP paths on macOS. On other machines, use `CMAKE_PREFIX_PATH`
if GMP is outside the standard search paths. No legacy p=2/motivic programs
are built by this configuration. Keep older shell-script builds separate.

```sh
cmake -S . -B build-p3/bp3-baseline -DCMAKE_BUILD_TYPE=Release
cmake --build build-p3/bp3-baseline -j 4
(cd build-p3/bp3-baseline && ctest --output-on-failure)
```

The arithmetic test includes 10,000 fixed-seed full-width ring comparisons,
unit inverses, negative integers, precision loss on division, and binary IO.
The pipeline test creates a **new directory on every invocation** under
`build-p3/bp3-baseline/Testing/p3-runs/`. It runs `mr_st 16 5`, `BPtab 16`, and
`mr_BP 16 4` twice, checks the primitive complex, and compares all generated
data bytes. Logs and a source/binary/data hash manifest remain in that directory.
It rejects bad arguments, missing input and an insufficient BP/I model.

Runtime memory and undefined-behavior checks can also be enabled:

```sh
cmake -S . -B build-p3/bp3-baseline-sanitize -DCMAKE_BUILD_TYPE=Debug -DP3_SANITIZERS=ON
cmake --build build-p3/bp3-baseline-sanitize -j 4
(cd build-p3/bp3-baseline-sanitize && ctest --output-on-failure)
```

Optional OpenMP builds use `-DP3_OPENMP=ON` and require an OpenMP runtime
(Homebrew libomp for AppleClang). The tested baseline uses one thread.

## Fresh sphere data

For a separately retained baseline outside the build directory:

```sh
python3 tests/run_p3_baseline.py --bin-dir build-p3/bp3-baseline --output-parent run-p3-baseline
```

For other cutoffs, create a **new** working directory, then run the three
executables there. Through BP cohomological filtration `L`, the BP/I model
must be computed through at least `L+1`. All three stages must have the same
internal-degree cutoff. The command-line packing limit is `t <= 511`; this
is a representation limit, not a claim of mathematical validation there.
The native CLI limits the BP length to `0 <= L < 40`. The chart runner
uses `2 <= L <= 39`. These are implementation limits.

The principal outputs are `16_BPAANSS_table.txt`, `16_BPBocSS_table.txt`, the
saved cofree generators and resolution, and `16_BPcpx` (primitive matrices).
The AANSS text uses `(t-s, s+i)`, where `i` is the additional I-adic filtration;
`[s-j]` identifies a cogenerator in cohomological degree `s`. In particular,
the `v0` tower on the unit does not increase cohomological degree. The corrected
Bockstein `deg=` field is also `t-s`. Existing data files retain their old labels;
regenerate in a new directory when using the corrected convention.

The [baseline tests](docs/BP3_BASELINE.md) check arithmetic and bounded chain
identities. Separate tests cover the additive cohomology of the primitive
complex and the signed Yoneda lifts.

The default `mr_BP` run makes the existing AANSS/Bockstein and 3-extension
outputs. The old named-product/Theta routines now require `--products`;
they are not a general BP Yoneda implementation.

## Bounded primitive-complex reports and charts

**Build the tools.** `--bin-dir` points to the compiled executables.
The degree-16 and degree-186 examples both use this build. Rebuild it
after changing the C++ sources or if an executable such as `bp3_inspect` is missing.

```sh
cmake -S . -B build-p3/bp3-baseline -DCMAKE_BUILD_TYPE=Release
cmake --build build-p3/bp3-baseline --target p3_bounded -j 4
```

**Generate a chart at your chosen range.** For a small worked example, use
the degree-16 command below. For degree 186, skip ahead to the degree-186
command. Each computes its own resolution and both charts. `--output-dir`
selects a new or empty folder for the resulting data and reports.

```sh
python3 scripts/run_bp3_range.py \
  --bin-dir build-p3/bp3-baseline \
  --output-dir output/bp3-runs/t16-s2-c2 \
  --max-degree 16 --max-s 2 \
  --bockstein-cutoff 2 --known-digits 40
```

Open `reports/chart.html` for the primitive cochain complex or
`reports/anss-e2.html` for its additive cohomology. The charts link to one another.
Read `reports/complex.txt` or compile `reports/complex.tex` for the cochain
matrices. `manifest.json` records the bounds and checks.
The default stored length is `max(2, max-s+1)` so the requested top reporting
degree has an outgoing map. A specified Bockstein cutoff applies independently
of that length to the inspection tables, while the native legacy table files
remain unchanged. The primitive chart labels `eta_R(v_I)[s-g]` as `v_I[s-g]`
and retains the stable `p{s}_{index}` identifiers for looking up saved coordinates.
See the
[technical implementation note](docs/BP3_STEP1_IMPLEMENTATION.md) for status
meanings, precision, test commands, and the run-folder layout.

Add `--open-browser chrome` to launch a fresh result in Google Chrome. To
refresh both views from an existing run and open the additive chart in Chrome, use:

```sh
python3 scripts/view_bp3_run.py output/bp3-runs/t16-s2-c2 --chart e2 --browser chrome
```

Clicking a dot keeps its notation, degrees, differentials, and verification
details in a right-hand panel. Use minus/plus, **100%**, or **Fit width**
above the chart to control its scale. Drag the divider to adjust the panel
width (or focus it and use Left/Right). This chart refresh does not rerun or
alter the resolution data; `--browser none` suppresses browser launch.
Omit `--chart e2` to open the primitive chart instead.

The additive chart puts one dot per cyclic summand, with the free sphere unit
shown separately. Its sidebar gives a primitive cocycle representative and,
for finite order, a boundary witness at the reported precision. The machine
readable report is `reports/anss-e2.json`. Certification uses the incoming and
outgoing matrices in each fixed internal degree and assumes the saved complex
comes from the exact sphere resolution. If a map is missing or the visible
ranks do not certify the group, the chart marks that bidegree with `?`.
Each dot has a run-local ID `e{s}_{t}_{k}`, where `t` is internal degree and
`k` counts the cyclic summands in that bidegree starting at zero. The sidebar
spells out a representative in the primitive cochain basis
`v_I[s-g] = η_R(v_I)[s-g]`. An unnamed one-term class can be displayed as
`cl(v_I[s-g])`. A sum of primitive terms can be a cycle even when its
individual terms have nonzero differential.

The chart assigns a Greek-letter or product name when a cited identification
and the computed cyclic group agree, up to a unit. In a group with several
summands, degree and order alone can leave the identification ambiguous.
Use a signed lift and reduction to compare a specific product with a chosen
target representative. For example, the chart names the order-three summand
at `(s,t)=(3,40)` after α₁β₃⁄₃. Applying the signed lift to `p2_1225`
gives `-2*p3_1151`, which represents the same class as `p3_1151`.

In a displayed formula a small fraction such as `−1/2` denotes its residue
at the indicated precision. For example, `(2 − 3^39)/25` retains the top
digit that would be lost by displaying `2/25` at precision 40. For each
representative the chart also tries factoring out a common unit. A ratio
inside the parentheses can itself be a fraction with a high-digit correction.
The chart checks that expanding the product recovers each stored coordinate
at full cycle precision and uses the factored spelling when it is shorter.
The copyable cochain arguments and each `representative` term's
`coefficient` field in the JSON give the integer residue accepted by the
product command.

The degree-50 command creates the input for the larger product examples below.

```sh
python3 scripts/run_bp3_range.py \
  --bin-dir build-p3/bp3-baseline \
  --output-dir output/bp3-runs/t50-s6-c6 \
  --max-degree 50 --max-s 6 --bockstein-cutoff 6 --known-digits 40
```

The default stored length is then `L=7`. The coefficient Bockstein cutoff
is an inclusive 3-valuation budget, not a resolution-length setting; it
does not change the saved primitive matrices. The internal-degree bound
permits `v2` coordinates through degree 48; `v3` starts at degree 52. See
the technical note for a complete command and the meaning of each bound.

For the degree-186 run, the requested filtration 38 uses BP length 39
and model length 40. Allow more than the default 120 seconds per native
command. The following example allows up to two hours per command. Choose
a new output directory for each fresh computation.

```sh
python3 scripts/run_bp3_range.py \
  --bin-dir build-p3/bp3-baseline \
  --output-dir output/bp3-runs/t186-s38-c37 \
  --max-degree 186 --max-s 38 \
  --bockstein-cutoff 37 --known-digits 40 --timeout 7200
```

For an existing run, open `reports/anss-e2.html` directly in Chrome.
When the inspection JSON exceeds 32 MiB, the primitive overview in
`reports/chart.html` links each bidegree to a page containing its full
internal-degree slice. On dense pages, selecting a cochain draws its
incoming and outgoing arrows. Expand its Bockstein records in the sidebar.
The additive chart still covers the whole range. Its representatives are
chosen from the checked matrices. The full Bockstein records remain in
`reports/complex.json`.

## Local cycle and relation reducer

Use a checked run folder and specify the cohomological degree `s` and full
internal degree `t`. Omit the terms to inspect the local presentation. Use
the chart's basis identifiers to supply a cochain. For example, in the
degree-16 run the following reduces \(10(e+3f)\) in stem 11.

```sh
python3 scripts/reduce_bp3.py output/bp3-runs/t16-s2-c2 --s 1 --t 12 \
  --term p1_2=10 --term p1_4=30
```

The JSON lists the adjacent bases in `bases` and the chosen cycles and
relations in `presentation`. Vectors use those basis orders. For this
example the generator `z0` is `["1", "3"]` in `(e,f)`, and the relation
`["9"]` has preimage `["1"]` in `(p0_3)`. The reduction returns coordinate
`["1"]`, the same preimage, and zero residual modulo \(3^{39}\). Its cycle
check uses the input precision \(3^{40}\). `normal_coordinates` use the
displayed cyclic factors, while `coordinates` use the `z` basis.

### Query a cochain from a saved run with the C++ reducer (Step 2)

The range command above produces both charts. To look up the class of
a specific cochain, point `bp3_run` at the saved degree-16 run. Substitute your own run path if needed.

```sh
bp3_run=output/bp3-runs/t16-s2-c2
python3 scripts/reduce_bp3.py "$bp3_run" --s 1 --t 12 \
  --native build-p3/bp3-baseline/bp3_inspect \
  --term p1_2=10 --term p1_4=30
```

Here you supply \(w=10(e+3f)\) by hand. The reducer prints its class
coordinate and a boundary preimage explaining the reduction. The signed
Yoneda lift can supply \(w\) in the same primitive coordinates when
computing a product.

The native reducer reads the recorded raw inputs and reuses the checked
primitive complex. The Python command checks the raw hashes before calling
it. For use by the lift, the `p3_local_reducer` library exposes
`p3::LocalReducer` in `p3_local_reduce.h`. Its inputs are sparse cochains
in the original primitive basis, and the checked complex must outlive the
reducer. The command defaults to the Python reference implementation.

The build checks compare both implementations on fresh degree-16 data.
To repeat the comparison on the saved degree-12 example and degree-50 run:

```sh
python3 tests/test_bp3_native_reducer.py --bin-dir build-p3/bp3-baseline \
  --small-run output/bp3-runs/t16-s2-c2 --wide-run output/bp3-runs/t50-s6-c6
```

Use `--output PATH` for a new JSON file or `--known-digits N` to query at
a lower recorded precision. A nonzero outgoing residual produces an
unresolved reduction with the residual in `cycle_check`. An unavailable
outgoing or incoming map also produces an unresolved status. The
presentation's relation orders and witness equations use its stated
modulus. For the precision rule and interpretation, see
[Step 2 of the development pipeline](docs/BP3_YONEDA_PIPELINE.md#2-build-a-local-cycleboundary-reducer).

## Signed BP lifts of the unit and alpha1

Use the native lift on a saved degree-16, length-3 resolution. This example reads the raw files in an existing chart run.

```sh
cmake --build build-p3/bp3-baseline --target bp3_lift -j 4
for bp3_class in unit alpha1; do
  build-p3/bp3-baseline/bp3_lift output/bp3-runs/t16-s2-c2/raw 16 3 "$bp3_class" \
    --through-s 1 --max-source-degree 12 --trace
done
```

`16 3` are the bounds of the stored resolution. `--through-s 1` checks
the squares at source levels `k=0,1` and constructs components through
`k=2`. `--max-source-degree 12` bounds source internal degree. The alpha1
lift raises `(s,t)` by `(1,4)`, so its last component needs `I^3` and
target degree 16. `--known-digits` sets the precision of the reported
signed identities and defaults to 40. The `--trace` option prints the
augmentation and the nonzero squares with their two compositions.

The loader reads `BPgens`, `BPres`, and the per-level `BPmaps` files.
It reconstructs each differential from its target cogenerator projection
and checks raw \(d^2=0\) in range. A saved unit quotient row proposes a
preimage \(p\) for a modeled basis element \(x\). The lift checks
\(d(p)=i(x)\) against the reconstructed differential before using it.
Saved quotient rows can omit columns unused by the differential projection.

For alpha1, the initial cochain is \(a=[1-0]\), normalized by
\(d(\eta_R(v_1)[0-0])=3a\). Each higher component solves the prescribed
values on the incoming injection with an augmented BP matrix and constant
unit pivots. Cofree adjunction extends the result to all raw source rows.
The final check compares \(dF_a\) and \((-1)^{s_a}F_a d\) on every basis
row in the source range. The left multiplier α₁ has sign −1. The unit uses the identity map.

For a hand check, set \(u=[0-0]\) and \(q=[2-0]\). The degree-8 row of
the alpha1 trace gives
\[
F^0(t_1^2u)=t_1^2a,\qquad d(t_1^2u)=2t_1a,\qquad d(t_1^2a)=q.
\]
The middle identity follows from the \(2t_1\otimes t_1\) term of
\(\Delta(t_1^2)\). The signed square gives \(F^1(t_1a)=-q/2\), where
\(2\) is a unit. Thus the printed columns are `dF=[2-0]` and
`Fd=(-1)*[2-0]`.

## Direct alpha1 products

The product command applies the signed comparison map to a primitive cocycle
and returns the primitive coordinates of its image. For an existing saved
resolution, the only executable it calls by default is `bp3_lift`. From the
repository root, build it in the shared build directory used above.

```sh
cmake -S . -B build-p3/bp3-baseline -DCMAKE_BUILD_TYPE=Release
cmake --build build-p3/bp3-baseline --target bp3_lift -j 4
```

**Example A.** Use the [degree-16 chart run](#bounded-primitive-complex-reports-and-charts). Starting with `p1_1 = eta_R(v1)[1-0]` in `(s,t)=(1,8)`,
the lift returns \(w=-3q/2\) in \((2,12)\), with \(q=\mathtt{p2\_0}\).
The summary displays the coefficient as \(-3/2\) modulo \(3^{40}\).
This nonempty cochain represents zero since \(d(f)=-3q\) and hence
\(w=d(f/2)\). Append `--reduce` to have the C++ reducer check that boundary
and return a witness on this chart run.

```sh
python3 scripts/product_bp3.py output/bp3-runs/t16-s2-c2 \
  --bin-dir build-p3/bp3-baseline --s 1 --t 8 --term p1_1=1
```

**Example B.** The lift takes \(q=\mathtt{p2\_0}\) to \(r=\mathtt{p3\_0}\)
in \((3,16)\). The degree-50 run contains \(I^4\), which supplies the outgoing
differential on \(r\). The optional reduction gives coordinate 1 in the
cyclic summand of order 3.

```sh
python3 scripts/product_bp3.py output/bp3-runs/t50-s6-c6 \
  --bin-dir build-p3/bp3-baseline --s 2 --t 12 --term p2_0=1
```

**Find the input for a chart class.** Select the additive dot and copy the
*Cochain arguments* under *Primitive cocycle representative*. These include
`--s`, `--t`, and one `--term` per nonzero coefficient. Each term of the
formula links to the primitive chart. Use the IDs and coefficients from
the same run. The index `i` counts all BP monomial
multiples of the cogenerators in filtration `S`. Its value can change
with the degree bound.

For example, in the degree-186 run the dot for \(\beta_{3/3}\) at stem 34,
filtration 2 has representative \([2-3]\). The 3 in brackets is the
cogenerator number. Its primitive basis ID is `p2_1225`.

```sh
python3 scripts/product_bp3.py output/bp3-runs/t186-s38-c37 \
  --bin-dir build-p3/bp3-baseline --s 2 --t 36 --term p2_1225=1
```

The lift gives \(-2r\), where the additive chart chose \(r=\mathtt{p3\_1151}\).
The reducer verifies \(-2r=r-d(\mathtt{p2\_1226})\) modulo \(3^{39}\).

In the same run the \(\beta_2\) dot (stem 26, filtration 2) requires three
primitive coordinates. The saved differential of each individual term is
nonzero. Their indicated linear combination is a cocycle.

```sh
python3 scripts/product_bp3.py output/bp3-runs/t186-s38-c37 \
  --bin-dir build-p3/bp3-baseline --s 2 --t 28 \
  --term p2_5=-1 --term p2_462=2 --term p2_867=-2
```

The coefficient of `p3_815` in this product is \(-1/2\) modulo \(3^{40}\).
The JSON gives its balanced integer residue `6078832729528464400`.
Indeed, twice that integer equals \(3^{40}-1\).

**Start from raw files.** Given the raw output of `mr_BP`, pass its directory
and the generation bounds `--max-degree T --resolution-length L`. To reproduce
Example B from scratch at \(T=16, L=4\), use the following commands from the
repository root. They create a fresh temporary directory under `output/` for
the saved resolution. The Steenrod model requires length \(L+1\).

```sh
cmake --build build-p3/bp3-baseline --target p3_anss bp3_lift -j 4
bp3_bin="$PWD/build-p3/bp3-baseline"
mkdir -p output
bp3_raw=$(mktemp -d "$PWD/output/bp3-yoneda-t16.XXXXXX")
(
  cd "$bp3_raw" &&
    "$bp3_bin/mr_st" 16 5 &&
    "$bp3_bin/BPtab" 16 &&
    "$bp3_bin/mr_BP" 16 4
)
python3 scripts/product_bp3.py "$bp3_raw" --max-degree 16 --resolution-length 4 \
  --bin-dir "$bp3_bin" --s 2 --t 12 --term p2_0=1
```

Repeat `--term` to specify a sum, or use `--zero` for a zero cochain.
The product convention is \(\alpha_1\cdot\beta=[F_{\alpha_1}^s(\beta)]\).
The command checks the source cycle, signed squares, and primitive
reconstruction and differential of the image modulo \(3^N\). The
source must satisfy `t+4 <= T` and `s+2 <= L`. Set `--known-digits N`
to work at a lower precision. Native raw files use 40 coefficient digits.

**Read the result.** `--json` prints version-2 JSON. `--output PATH` saves
it to a new file. The default `result_kind` is `primitive_cocycle` and
`product_cochain` gives the representative in the target primitive basis.
With `--reduce` on a checked run, `result_kind` is `reduced_product`
and the diagnostic also reports source and target quotient coordinates,
visible relations, boundary witnesses, and their precision. Build
`bp3_inspect` in the same directory for this option.

```sh
cmake --build build-p3/bp3-baseline --target bp3_inspect -j 4
python3 scripts/product_bp3.py output/bp3-runs/t16-s2-c2 \
  --bin-dir build-p3/bp3-baseline --s 1 --t 8 --term p1_1=1 --reduce
```

To run the product regression suite on fresh data and the retained examples,
use the shared build directory.

```sh
cmake --build build-p3/bp3-baseline -j 4
python3 tests/test_bp3_products.py --bin-dir build-p3/bp3-baseline \
  --run output/bp3-runs/t16-s2-c2 --run output/bp3-runs/t50-s6-c6
```

The suite compares the optional native quotient reduction with the Python
reference. CTest runs it as `bp3_alpha1_products`. See the
[product output and precision conventions](docs/BP3_PRODUCT_HANDOFF.md).

## All ordered Yoneda products in a chart range

First generate the [degree-50 run](#bounded-primitive-complex-reports-and-charts) above.
Select inclusive bounds for both inputs and their target. Here `--max-degree` means **internal
degree** \(t\). The optional `--max-stem` also bounds \(t-s\).

```sh
cmake --build build-p3/bp3-baseline --target bp3_lift bp3_inspect -j 4
python3 scripts/yoneda_products_bp3.py output/bp3-runs/t50-s6-c6 \
  --bin-dir build-p3/bp3-baseline --max-degree 50 --max-s 6 \
  --output output/bp3-runs/t50-s6-c6/reports/ordered.csv
```

This example gives 233 ordered pairs. The command prints one line per pair and
writes all rows to the CSV. It includes the unit, zero products, and each square
once. Products of general linear combinations follow by bilinearity. Choose a
new CSV path for a new calculation. Omitting `--output` writes to the run’s
`reports` folder with the chosen bounds in the filename. Omitting the degree
and filtration bounds requests the whole chart. Each product requires the
saved outgoing differential at its target, through \(I^{s_a+s_b+1}\).

For the row with left input \(a\) and right input \(b\), the program builds
the signed cofree chain map extending the saved primitive cocycle for \(a\)
and evaluates \(F_a^{s_b}(b)\). It reuses that lift for other right inputs.
The row with reversed inputs comes from the lift extending \(b\). The CSV
gives both input IDs, available familiar names, and the input and target
filtrations, internal degrees, and stems.

| CSV field | Meaning |
| --- | --- |
| `product_cochain` | Sparse output of the native lift in the target primitive basis. Coefficients are integer residues at `cycle_digits`. |
| `class_coordinates` | Coefficients of the original target chart generators, indexed by their chart IDs. An empty object `{}` denotes the zero class. |
| `quotient_digits` | Precision used to verify the equality modulo incoming boundaries. |
| `swap_sign`, `swap_verified` | Sign and check comparing the two independently evaluated products in the target group. |

The batch always uses the C++ reducer. The direct α₁ command with `--reduce`
reports local coordinates. The batch converts those coordinates to the saved
chart basis before comparing orders.

The reducer takes every product in a target bidegree together with that
bidegree’s saved generator representatives. This determines the coordinates
even when the target has several summands. For example, in the degree-50 run
\(F_{\alpha_1}(\beta_{3/3})=-2\,\mathtt{p3\_31}\) and
\(F_{\beta_{3/3}}(\alpha_1)=\mathtt{p3\_31}\). Both have coordinate 1 on
`e3_40_0` at quotient precision 39. In the same run \(\alpha_1\beta_3\)
has coordinate 3 on `e3_48_0`, a generator of order 9. Its product therefore
generates the order-three subgroup. Primitive IDs depend on the saved run.

## Larger sphere chart and the two-cell complex C(alpha1)

At the prime 3, the class called `h0` by this program is

```text
(eta_R(v1) - eta_L(v1))/3
```

in Adams--Novikov bidegree `(stem, filtration) = (3, 1)`.  It detects the
stable element `alpha1 : S^3 -> S^0`.  Its cofiber is denoted consistently by
`C(alpha1) = S^0 union_{alpha1} e^4`.

The following computes a larger sphere example through internal degree 40 and
resolution length 8.  The Steenrod resolution must be one step longer.

```sh
mkdir run-p3-d40-l8
cd run-p3-d40-l8
../build-p3/bp3-baseline/mr_st 40 9
../build-p3/bp3-baseline/BPtab 40
../build-p3/bp3-baseline/mr_BP 40 8 --products
cd ..
```

The following historical viewer workflow needs the optional named-product files.
It is outside the small baseline validation. Generate browser data from those tables:

```sh
python3 web/scripts/generate_web_data.py \
  run-p3-d40-l8/40_BPAANSS_table.txt \
  run-p3-d40-l8/40_BPBocSS_table.txt
python3 -m http.server 4173 --directory web
```

Open the sphere chart at
`http://localhost:4173/index.html?data=40_BPAANSS_table`, the two-cell AHSS
page at `http://localhost:4173/index.html?data=40_BPCAlpha1_AHSS`, and the
result after taking the attaching-map homology at
`http://localhost:4173/index.html?data=40_BPCAlpha1_AANSS_E2`.

The `C(alpha1)` AHSS chart is assembled from two shifted copies of the initial
sphere AANSS page.  Its top-cell copy is shifted by
four stems, and its cellular attaching differential sends `top(x)` to
`bottom(h0*x)`.  On transient AANSS classes this initial-page `h0` action is
read from `40_BPBocSS_h0.txt`, projected to the AANSS generators, and checked
against `d_r h0 = h0 d_r`; the final `40_BPAANSS_h0.txt` supplies permanent
classes.  Taking the cellular homology first gives the displayed AANSS `E2`
page for `C(alpha1)`.  The already-computed sphere AANSS differentials are then
induced on that page and remain visible in the page selector.

The chart coordinates are `(stem, AANSS filtration)`.  Cellular AHSS
filtration is deliberately not another plotted coordinate.  Multiplication by
`a0` may be drawn as an overlay, but its chains are not collapsed into
`Z/3^k` nodes: additive extensions belong to the ANSS target, not to this
AANSS-page visualization.  At truncation boundaries the converter only
reports bidegrees for which every required initial-page `h0` value was
computed.
