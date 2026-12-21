# The exact leading constant on the cross-order shear-2/shear-3 rail

[Lagrange's unknown-order linked margin](https://github.com/eliottcassidy2000/math/blob/5924397b07ca1ab25eea96eef959543d247022fb/research/lagrange-riesel-unknown-order-sharp-linked-read-margin.md) uses the negative Pell equation to attain the order N^−4. The norm −1 orbit is not the closest one on the very same marked pair of shears. Here the exact best leading constant on that rail is
```
 680 π² − (56/3) π⁴,
```
attained by norm −17. This is not a claim about the best constant over all shear or frequency choices.

Use the primitive frequency-one pair for shear 2 at order n and shear 3 at order m, with n odd, 3∤m, and n,m tending to infinity. Let ε be the sup separation of their two linked values and H=max(n,m). Any sequence with H⁴ε bounded has m/n→√2 and m²−2n² bounded: the first assertion follows from the leading deficits 20π²/n² and 40π²/m² of the eigenvalues from 4, and the next follows from Taylor's expansion to order four after n and m are known comparable. In particular H=m eventually. Take an integer subsequential norm e=m²−2n². For k=1,2 the signed eigenvalue differences satisfy
```
 m⁴ [λ_k(n,2)−λ_k(m,3)]
   → −40π² k² e − (56/3)π⁴ k⁴ .
```
Indeed 5/n²−10/m² =5e/(n²m²); the fourth-power sums contribute 17(m/n)^4−82→−14. The sixth-order remainder vanishes after multiplication by m⁴.

The limiting sup norm divided by 40π² is
```
 F(e)=max(|e+β|, |4e+16β|),   β=7π²/15 .
```
Its continuous minimum is at e=−17β/5, between −17 and −14. The odd n condition gives e≡2,6,7 mod 8, excluding −16 and −15. Convexity and monotonicity away from the continuous minimum therefore reduce to the endpoints −17 and −14. Using 3.14<π<22/7 gives F(−17)=17−β<16β−56=F(−14); both norms are evaluated by the displayed max. Thus every admissible sequence has liminf at least the stated constant (unbounded scaled margins do not compete).

The orbit
```
 m+n√2 = (1+3√2)(3+2√2)^(4j),   j≥1,
```
has norm −17, keeps n odd, and keeps m≡1 mod 3, since the unit's fourth power acts identically on these two coordinates modulo 3. It gives an infinite sequence of distinct orders and attains the constant. Relative to the original norm −1 example, this is real cancellation between the integer norm error and the Taylor fourth-order term, not a change in the sharp exponent.

More generally, on any fixed frequency-one shear pair q,s with A=1+q² and B=1+s²>A, each bounded integer defect e=A m²−B n² leads to the two-coordinate limit
```
 −4π² k² e·(B/A)
 + (4/3)π⁴ k⁴[(1+q⁴)(B/A)² − (1+s⁴)],  k=1,2 .
```
Thus along a fixed rail bounded-budget optimization becomes a quadratic-norm feasibility problem with the unit congruences. There is no claim that all such integers e are represented.
