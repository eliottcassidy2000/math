# Adaptive thin bins improve the finite splice coefficient

The [equal-width finite splice](./absolute-shtuka-ordered-bin-clock-fifth-order-finite-splice.md) can be improved by letting the thin bin width decrease as the total grows. For fixed rational r≥1, write h=r/(r+1). At initial state a=A/r² an admissible rational continuation attains normalized deficit at most
```
F(1/r²) + h⁵(3/5−1/r) A⁻² + O_r(A⁻³).
```
At r=1 this is F(1)−1/(80A²)+O(A⁻³), twice the previous constructive credit. This is not a lower bound on the optimal finite deficit.

Use the same clock prefix and legal switch T as in the equal-width proof. At its endpoint B the previous width a satisfies aB=1+O_r(B⁻¹) and aB≥1. At each current total u≥B append the rational width
```
b=1/u−1/u³+2/u⁵.
```
This is positive for large u, and b(u+b)≥1: multiplying gives 1+5u⁻⁶−4u⁻⁸+4u⁻¹⁰. Thus every subsequent state has previous width at least 1/current total; the next transition is legal. Moreover the previous width at any subsequent u differs from 1/u by O(u⁻⁷), by the same polynomial identity and comparability of successive totals. These rational steps run to unbounded total (otherwise the increases would be bounded below).

After the first step use the [exact one-step deficit](./absolute-shtuka-ordered-bin-tail-cubic-budget.md). Substituting previous width 1/u gives D=b²/[u(u+b)(u+2b)]. The O(u⁻⁷) error in the previous width changes D by a relative O(u⁻⁶), since the denominator's varying positive term is linear in that width. Consequently
```
D = b u⁻⁴(1−4u⁻²+O(u⁻⁴))
  = ∫_u^(u+b) (v⁻⁴−2v⁻⁶) dv + O(b u⁻⁸).
```
Indeed bu=1−u⁻²+O(u⁻⁴), and the denominator relative to u³ is 1+3u⁻²+O(u⁻⁴). Integrating v⁻⁴ over this interval introduces the −2u⁻² relative correction; the −2v⁻⁶ term supplies the other half. On the very first step, aB=1+O_r(B⁻¹) instead gives O_r(B⁻⁶) absolute error, which is enough. Summing the interval integrals and their errors gives physical thin deficit 1/(3B³)−2/(5B⁵)+O_r(B⁻⁶). As the continued total grows, the exact stopping charge tends to zero, so finite rational paths approximate the bound.

The limiting feedback value at the seam is 1/3−1/B²+O_r(B⁻³) in normalized units; subtracting it leaves (3/5)/B²+O_r(B⁻³), replacing 4/5 in the previous splice. Discount back to A units and subtract the same telescoping interior credit h⁵/(rA²). The improvement comes from continually readjusting the thin width to the current count scale, not from modifying the limiting reciprocal clock.
