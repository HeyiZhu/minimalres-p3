# Historical baseline for BP arithmetic at p = 3

This report covers the September 2026 arithmetic and build milestone.
See the [current Yoneda workflow](BP3_YONEDA_PIPELINE.md) for the later
implementation and [the README](../README.md) for a reproducible run.

The original baseline starts at `6ec32ec` and incorporates arithmetic,
input checks and tests from `06b7107`.

## What changed

- `Z3::unit(-1)` previously reduced an unsigned conversion of -1 and gave the
  wrong residue. The donor regression test was run before the fix and failed
  on exactly this assertion. Negative integers, including `INT_MIN`, now
  map correctly into Z/3^40. Negation of zero is canonical.
- Addition and multiplication normalize residues and avoid 64-bit overflow.
  Newton inversion starts with the correct F3 inverse and rejects nonunits.
  Polynomial pivot inversion rejects zero, nonconstant, and nonunit-constant
  pivots instead of using the first coefficient without checking it.
- Power-of-3 division checks divisibility and available precision. The new
  `divide_with_precision` returns a representative **and its known number of
  digits**. Successive divisions can carry that number forward.
- Residue IO keeps the existing native eight-byte format, canonicalizes old
  residues, and rejects short reads and failed writes. The GMP-based rational
  helper now has explicit sign/magnitude IO checks, checked integer powers,
  and integral conversion without truncating signed display to 32 bits.
- At this milestone the CMake build contained only `mr_st`, `BPtab`, `mr_BP` and baseline
  tests. Serial execution is the default; GMP and optional OpenMP are located
  explicitly. Legacy p=2/motivic tools are not CMake targets here.
- Bad arguments, missing BP inputs and too-short BP/I models produce errors.
  The default BP run omits the old named-product/Theta pass; `--products`
  enables it explicitly. Existing 3-extension table generation remains.
- The Bockstein text stem now uses `t-s`, matching the actual p=3 degree data,
  rather than the inherited `2t-s`. The Steenrod text summary includes the
  cutoff column, which also prevents an invalid array access at degree zero.
- `BP::vector2algebroid` now throws an explicit unimplemented-operation error.
  The baseline checks that guard and uses the existing forward conversion.

## Coefficients and precision

The stored coefficient ring is R = Z/3^40, where
`3^40 = 12157665459056928801`; it is neither exact Z_(3) nor F3. All public
Z3 arithmetic produces canonical residues in `[0,3^40)`. Text uses balanced
signed representatives. Binary words retain native byte order; the run
manifest records the host byte order. These are local computation files,
not a new portable interchange format.

If `x` is known modulo 3^N and divisible by 3^n, its quotient is determined
only modulo 3^(N-n). The balanced section selects a convenient representative;
it supplies no missing digits. For example, multiplication by 3 sends both
0 and 3^39 to zero modulo 3^40. Dividing that zero cannot decide which value
was present. The tests verify quotient congruences and multiplication back
for every n from 0 through 39, and verify precision loss under successive
division. Division that exhausts the known precision is rejected.

The old `divide` interface still discards precision metadata for compatibility
with existing named-product routines. New BP lifting/reduction code must use
the precision-aware interface and propagate precision through later arithmetic.
This milestone does **not** retrofit precision propagation throughout the
legacy spectral-sequence code. The old zero-valuation sentinel 35536 remains
for compatibility: it means a zero residue, hence valuation at least 40, not
an exact valuation of an unknown 3-adic lift.

`Qp` is the exact rational construction helper `numerator * 3^valuation`
with a GMP integer numerator and a bounded signed valuation. It supports the
denominators needed in structure-map construction, not general rational
inversion; `Qp::inverse` remains explicitly unsupported. Its generic
sign/magnitude serialization and `Q3_int::save` are different formats:
`Q3_int::save` writes integral residues for **Z3::load** to consume.

## Degree and sign contract for the BP lift

| Symbol | Meaning |
| --- | --- |
| t | Full internal BP degree; `|v_i|=|t_i|=2(3^i-1)` |
| s | Cohomological degree in the cofree resolution |
| t-s | Stable stem |
| i | Additional I-adic filtration, I=(3,v1,v2,...) |
| AANSS `deg=(x,y)` | `(t-s, s+i)`, not `(t-s,s)` in general |
| Bockstein `deg=x` | `t-s`; its coefficient filtration is 3-adic |

The leading AANSS monomial `3^a v1^e1 ...` has
`i = a + e1 + ...`; multiplying the unit by 3 increases i, not s.
The displayed AANSS table is associated-graded information. Assembling ANSS
E2 requires resolving 3-power extensions; chart positions alone do not do it.

The first CLI argument is full internal t. The packed exponent representation
has five variables and 32-bit indices, with digit capacities `(128,32,10,4,2)`.
Degree 512 would overflow the v1 and v2 digits, so CLI degrees are restricted
to at most 511. That limit is only a representation bound. The verified
sphere example here uses t<=16, not the whole allowed range.

For consistency with the current CSV, the left input `a` in degree
`(s_a,t_a)` supplies the lift `F_a^k: I^k -> I^(k+s_a)` of internal degree
`t_a`. It satisfies `d F_a = (-1)^s_a F_a d`. The row `(a,b)` evaluates
`F_a^(s_b)(b)`. Both orders are computed separately in the current program.

## What the tests establish

`z3_q3_arithmetic` uses fixed seeds for 10,000 full-width addition/product
comparisons against independent 128-bit arithmetic, many unit inverses,
negation, all 40 division exponents, F3 conversion, and binary IO failures
and round trips. Assertions stay active in Release builds.

`bp3_fresh_sphere` creates two new directories and runs:

```text
mr_st 16 5
BPtab 16
mr_BP 16 4
bp_baseline_test 16 4
```

The native BP check verifies `etaR(v1)-etaL(v1)=3*t1`, and verifies that the
underlying left-BP vector for `etaR(v1)` has two terms. This tests that a BP
primitive cannot be treated as an isolated raw cogenerator. It reconstructs
the primitive differential from the saved cofree data using `etaR(v^e)`,
compares it to the saved primitive matrices, and checks all rows for valid
indices, canonical coefficients, degree preservation and d^2=0 modulo 3^40.
There are 15 differential rows, 8 nonzero rows, and 14 composable rows in
this example. The degree-four differential is 3 times a unit, and its
filtration-one target is a cycle; both text formats place it in stem 3.
All 48 generated data files agree byte-for-byte between the two fresh runs.

The same runner checks bad/missing arguments, exhausted coefficient precision,
missing input, insufficient model length and a degree-zero sphere run.
Source, executable, configuration and data hashes are retained in each run's
`manifest.json`, alongside complete logs. See `LOCAL_BUILD.md` for commands.

Validation on 29 September 2026 (AppleClang 21, macOS ARM64):

- Release build: both CTest suites passed.
- Debug build with AddressSanitizer and UndefinedBehaviorSanitizer, configured
  to stop on undefined behavior: both suites passed.
- The Release and sanitizer runs also agree on all 48 generated data files.
- Compiler warnings from inherited templates remain.

These are arithmetic/build checks and bounded modular chain checks. They are
not a proof of the Hopf-algebroid identities in every degree, exactness of
the full resolution, cutoff stability, or correctness of every legacy table.
There is no outgoing differential beyond the saved top cohomological degree;
a top-degree entry must not be called a cycle merely because that map is
missing. These baseline tests cover the input to the later Yoneda implementation.

In particular, `SS.h::simplify` currently returns `Boundary` for a nonzero
remainder above its filtration cutoff. That is a legacy table-building
convention, not an exact boundary certificate. The new BP reducer must keep
such tails and distinguish exact-within-recorded-precision, unknown, and
truncated results, with explicit boundary witnesses where available.

## Original plan for the next milestone

1. Load the saved injections, quotients and cofree generators with degree and
   precision metadata. Check unit pivots and quotient sections. Represent
   target-cogenerator values as genuine BP polynomials. Keep all raw source
   positions; do not restrict the map's domain to source cogenerators.
2. Adapt the **target-cofree** universal property from the clean donor at
   `4c2463ee0177d6237f7f0195390e0b3e2d74535b`: extend a BP-linear cogenerator
   projection via the source coaction and etaR. BP left/right units and the
   primitive input `etaR(v^e)` need explicit treatment. The current guarded
   `vector2algebroid` path can remain unused.
3. Solve prescribed values with augmented elimination `[injection | values]`,
   applying every row operation to both blocks. Use checked constant unit
   pivots; retain signs, polynomial coefficients and precision. Verify the
   prescribed values after solving and the signed chain condition on every
   source row that is fully inside the cutoff. Check each target summand's
   local degree bound, not just the total target rank.
4. Build a BP cycle/boundary reducer that records witnesses, 3-power
   extensions, precision and unresolved tails. The motivic tau coefficient
   casts and the legacy high-filtration `Boundary` convention are unsuitable.
5. Test the unit, alpha1 squared, signed commutativity with both orders
   computed, associativity, boundary independence and stability on increasing
   both degree and filtration. Only then connect the CSV/TXT/chart layer.

Finite BP-comodule input and sphere-module actions follow those checks.
Moore/C(alpha1) chart postprocessing is not general finite-complex input,
and an arbitrary finite complex has no internal product without extra
structure. The resolved 86 motivic review cases are donor evidence only;
they do not validate BP coefficients, signs or products.
