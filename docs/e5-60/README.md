# The last digit of `e5_60_0`

[Download the interactive charts](https://github.com/HeyiZhu/minimalres-p3/raw/refs/heads/bp3-yoneda2/docs/e5-60/bp3-chart.zip).
Unzip the folder and open **`anss-e2.html`** in a browser. Keep `chart.html` next to it.
No build or server is needed.

![Additive sphere ANSS E₂ near stem 55. The highlighted summands have coordinates (55,5) and (54,6) in stem and filtration.](stem-55.svg)

1. The additive chart opens at **`e5_60_0`**, in stem 55 and filtration 5.
   Its saved primitive representative $g$ passes the cycle check modulo $3^{40}$.
   The chart guarantees 39 digits for its coordinates.
2. Click **P = [5-4]** above the chart. This opens the primitive complex at
   `p5_1189`. Its differential is $dP=168T$, with $T=$ `p6_831` in filtration 6.
3. Click **Class of T** for the other highlighted dot, **`e6_60_0`**, of order 3.

In the chart's factored expression for $g$, the last coefficient inside
the parentheses is $(-2039-3^{39})/7168$. Dropping the $-3^{39}$ in that
numerator adds $3^{39}P$ to the **whole** vector modulo $3^{40}$, since
the prefactor divided by 7168 is 1 modulo 3. This corrected vector lifts
to a 3-local cocycle. The download preserves the original chart values.

To see the obstruction, let $C$ be the primitive complex in internal degree 60.
For the connecting map from multiplication by $3^{40}$ on $C$,
$\partial[3^{39}P]=56[T]=-[T]$. Thus the two vectors give distinct
classes modulo $3^{40}$ and coincide modulo $3^{39}$.

The download contains all 513 additive summands through internal degree 186
and filtration 38. It includes primitive details only for $t=60$.
The [full calculation](../../LOCAL_BUILD.md#bounded-primitive-complex-reports-and-charts)
uses the degree-186 command with Bockstein cutoff 37. The basis IDs refer to that run.
