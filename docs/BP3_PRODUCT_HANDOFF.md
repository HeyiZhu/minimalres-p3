# The signed alpha1 lift and optional cohomology coordinates

`scripts/product_bp3.py` computes \(w=F_{\alpha_1}^s(\beta)\) for a homogeneous
primitive cocycle \(\beta\) in a saved BP sphere resolution. Its default
output gives \(w\) in primitive coordinates. The induced cohomology class
\([w]\) is the Yoneda composition in the complex at the stated precision.
A nonempty coefficient list can represent a boundary.

For general left multipliers and both orders, use the
[batch product command](../LOCAL_BUILD.md#all-ordered-yoneda-products-in-a-chart-range).
The direct command below specializes to α₁. Its optional
`normal_coordinates` use the local reducer basis. The batch command
also reduces the saved chart representatives to express each answer in
the chart basis, in the CSV field `class_coordinates`.

## Evaluation on the saved resolution

The native evaluator `bp3_lift` reads the coefficient structure tables
(`etaL`, `R2L`, `delta`), the resolution layout and differential
projections (`BPgens`, `BPres`), and the split maps (`BPmaps0` through
`BPmapsL`). A run folder supplies the generation bounds from its manifest.
For a standalone directory of raw files, pass the generation bounds
`--max-degree T --resolution-length L`. From the same directory of native
executables one can generate these inputs with `mr_st T L+1` (using the
integer value of \(L+1\)), `BPtab T`, and `mr_BP T L`.
[Runnable example](../LOCAL_BUILD.md#direct-alpha1-products)

The result records SHA-256 hashes of the raw inputs. On an archived run,
the command verifies these against the manifest. If chart generation
stopped after `mr_BP` succeeded and before the runner recorded those
hashes, the lift can still use the completed resolution.
`source.hashes_checked_against_manifest` distinguishes an archived hash
comparison from hashes computed for this evaluation alone.

A primitive basis index selects a cogenerator and a BP monomial in the
saved ordering. The lift embeds its vector as \(\eta_R(v^I)[s-g]\), applies
the cofree comodule map \(F^s\), projects by the target counit, and
re-embeds the extracted target coordinates. Equality with the raw image
checks primitiveness. This matters even when the counit vanishes, as it
does on the nonzero raw vector \(t_1[1-0]\). The evaluator checks the
augmentation condition, signed squares \(dF=-Fd\), and the source and
target cycle equations. In particular, replacing \(\beta\) by \(\beta+dh\)
changes \(w\) by the boundary \(-dF(h)\) in the checked range.

The lift shifts \((s,t)\) by \((1,4)\), so an input requires \(t+4\le T\)
and \(s+2\le L\). The extra filtration level supplies the target outgoing
differential. Native arithmetic stores 40 base-3 digits. All stated
checks on the returned cocycle are modulo \(3^N\) at the product's
`known_digits`. A Bockstein cutoff is a parameter of the inspection tables.

## Reading version-2 JSON

| `result_kind` | Computation | How to read the result |
| --- | --- | --- |
| `primitive_cocycle` (default) | Native signed lift and primitive evaluation | `product_cochain` represents the product in the target primitive complex. A coefficient is a cochain coordinate. |
| `reduced_product` (`--reduce` on a checked run) | The same evaluation followed by the native Step 2 reducer on source and target | `target.reduction.normal_coordinates` gives coordinates in the reported target presentation at its stated precision. |

The product summary can display a residue \(x\) modulo \(3^N\) as a short
fraction \(a/b\) when \(3\nmid b\) and \(bx\equiv a\pmod{3^N}\).
The JSON `product_cochain` coefficients are balanced integer residues
written as decimal strings.

Both modes record the bidegrees, inputs, product representative, lift
checks, and signed-square counts. To read a historical version-1 result
from this wrapper, use its `input` and `target` reduction records. In
version 2, check `result_kind` before accessing those records.

The optional diagnostic uses `bp3_inspect` and the checked run's Step 1
inspection data to match the two bases. It verifies a boundary witness
\(h\) for
\[
  w=\sum_i c_i g_i+d h\pmod{3^M},
\]
where \(g_i\) are the local reducer’s target factor representatives and \(M\) is
the target reducer's `known_digits`. Source reduction, target reduction,
and lift evaluation each carry their own precision. The reducer can lose
digits when it accounts for a nonunit pivot. Charts and the standalone
`reduce_bp3.py` command use the same local algebra independently of a lift.

## Two worked examples

These commands use the [degree-28 example](../README.md#reproduce-65-ordered-products).
Omit `--reduce` to see only the cochain and lift checks.

```sh
python3 scripts/product_bp3.py output/bp3-runs/t28-s5-c3 \
  --bin-dir build-p3/bp3-baseline --s 1 --t 8 --term p1_1=1 --reduce
python3 scripts/product_bp3.py output/bp3-runs/t28-s5-c3 \
  --bin-dir build-p3/bp3-baseline --s 2 --t 12 --term p2_0=1 --reduce
```

| Input \(\beta\) | Default target representative \(w\) | Result of the optional reduction |
| --- | --- | --- |
| \(\eta_R(v_1)a=\mathtt{p1\_1}\) at \((1,8)\) | \(-3q/2\) at \((2,12)\) | Zero, since \(d(f)=-3q\) gives \(w=d(f/2)\). The program can return another preimage with the same differential. |
| \(q=\mathtt{p2\_0}\) at \((2,12)\) | \(r=\mathtt{p3\_0}\) at \((3,16)\) | Coordinate 1 in a cyclic factor of order 3, with \(d(\eta_R(v_1)q)=3r\). |

In Example A, the balanced residue for \(-3/2\) modulo \(3^{40}\) is
6078832729528464399. In Example B, the single coefficient 1 in the
primitive basis already describes the output of the lift. The additional
order and quotient coordinate come from the diagnostic.

`tests/test_bp3_products.py` exercises the two examples, changes of
representative by boundaries, primitive reconstruction, precision and
invalid inputs. It compares the optional native quotient coordinates and
witnesses with the Python reference and the saved differential matrices.
The native helper test also checks the nonprimitive counit example.
