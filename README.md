# Yoneda products on the 3-primary sphere ANSS E₂ page

Compute the additive groups of the sphere’s Adams–Novikov E₂ page at 3 and
the ordered products of their chosen generators. The native C++ code lifts
cocycles on the BP comodule resolution. The Python driver generates two
charts, runs the lifts and exports a CSV in the additive chart’s basis.

This branch builds on [Guozhen Wang’s minimal resolution](https://github.com/pouiyter/MinimalResolution)
and Eva Belmont’s prime-3 work and Yoneda lifting method. Her
[ANSS data](https://github.com/ebelmont/ANSS_data) explain the older table formats.

## Reproduce 65 ordered products

Use a POSIX shell, a C++11 compiler, CMake 3.18+, GMP with C++ headers,
and Python 3.9+ (standard library only). From the repository root, run
the following commands with a **new** output directory. The bound 28 is
the full internal degree `t`. The charts plot stem `t-s` against filtration `s`.

```sh
cmake -S . -B build-p3/bp3-baseline -DCMAKE_BUILD_TYPE=Release
cmake --build build-p3/bp3-baseline -j 4
(cd build-p3/bp3-baseline && ctest --output-on-failure)

run=output/bp3-runs/t28-s5-c3
python3 scripts/run_bp3_range.py \
  --bin-dir build-p3/bp3-baseline --output-dir "$run" \
  --max-degree 28 --max-s 5 --bockstein-cutoff 3 --known-digits 40
python3 scripts/yoneda_products_bp3.py "$run" \
  --bin-dir build-p3/bp3-baseline --max-degree 28 --max-s 5
```

The example has **13 additive generators** including the unit and **65 ordered
pairs** with targets in range. There are 32 nonzero products and 33 zero
products. For 25 of the zero products the cochain itself is nonzero.

| Open in the run’s `reports/` directory | What to inspect |
| --- | --- |
| `chart.html` | A dot is a primitive basis element. Click it to see the cochain differential. |
| `anss-e2.html` | A dot is an additive summand. Click it for the chosen representative and order. |
| `yoneda-products-t28-s5.csv` | Each row gives the native cochain and the class in the original chart basis. |

## Read a product

The **left** input supplies the lift. The row for `a,b` evaluates
$F_a^{s_b}(b)$. The reverse row uses a separate lift. The program checks
graded commutativity after reduction by boundaries.

| Left | Right | `product_cochain` in mathematical notation | `class_coordinates` |
| --- | --- | --- | --- |
| α₁ | α₂ | −3/2 · `p2_0` | `{}` |
| α₂ | α₁ | −3 · `p2_0` | `{}` |
| α₁ | β₁ | `p3_0` | `{"e3_16_0":"1"}` |
| β₁ | α₁ | `p3_0` | `{"e3_16_0":"1"}` |

The first row vanishes because $d([1\text{-}1])=-3[2\text{-}0]$ and 2 is
a unit. The CSV encodes −3/2 as the integer residue `6078832729528464399`
modulo $3^{40}$. The surviving product lies in stem 13, filtration 3.

The checks are finite precision. `cycle_digits` measures the cocycle check
and `quotient_digits` measures equality modulo boundaries. The latter can be
smaller. Greek-letter labels identify selected generators up to units.
Use chart IDs from the same run when comparing coefficients.

## Where to go next

- [Open the degree-186 chart example](docs/e5-60/README.md) for a closer look at the last digit of `e5_60_0` in stem 55.
- [Mathematics and code, from the complex to the CSV](docs/BP3_YONEDA_PIPELINE.md)
  ([LaTeX source](docs/BP3_YONEDA_PIPELINE.tex)) explains the lift, signs, examples and precision.
- [Build and command reference](LOCAL_BUILD.md) covers [other bounds](LOCAL_BUILD.md#bounded-primitive-complex-reports-and-charts)
  and [all ordered products](LOCAL_BUILD.md#all-ordered-yoneda-products-in-a-chart-range).
- [A single α₁ product](docs/BP3_PRODUCT_HANDOFF.md) can be evaluated on raw resolution files.
  Add `--reduce` on a checked chart run for a boundary witness in the local presentation.
- [Ordered product tests](tests/test_bp3_yoneda_range.py) exercise the example above,
  including both orders, signed squares and an associativity check.

The older [web viewer](web/README.md) displays algebraic Novikov and related
tables. The two charts above open directly from the run folder. Use the CMake build above for this branch.
