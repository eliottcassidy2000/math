# Exact density of the deep wild branch

Use the [two-scale normal form](https://github.com/eliottcassidy2000/math/blob/a9c8189532f804864e50c7774ae222beef68627c/research/markoff-hurwitz-critical-wild-mixed-two-scale-normal-form.md) in the deep marked ball. Let m≥2, s=m−2 and normalize by 3^(m+4), so the equation there is d−W²+3^s UV=0 with independent uniform 3-adic W,U,V, and d the scaled critical value. Define p_n=Pr(d−W²+3^s UV is zero modulo 3^n).

At resonance d=0 put j=ceil(s/2) and e=2j−s∈{0,1}. Then
```
p_n = 3^(−ceil(n/2))                              for 0≤n≤s;
3^n p_n = 3^(s−j) [(2/3)(1+Σ_(i=1)^L a_i)+a_L/3]  for n=s+L>s,
a_i=3^(−max(0,ceil((i−e)/2))).
```
In particular the limiting density is exactly (2/3)·3^floor(s/2)·(2+e): the prefactor alternates between 4/3 and 2 across the two parity scales. The same normalization at the paper's original modulus adds the fixed coordinate-ball and valuation factors; the displayed density is for the normalized local chart.

Proof: below the plane's activation depth the equation just tests W². Above it the condition W∈3^j Z_3 is necessary, and after writing W=3^j w the remaining congruence is UV=3^e w² mod 3^L. The tail probabilities for the target valuation are exactly a_i. Use the [product count](https://github.com/eliottcassidy2000/math/blob/6750b2a8d200b8e9cadd70fcc52125c5b5609e3a/research/markoff-hurwitz-critical-mixed-derivative-resonant-valuation.md) and sum over that valuation. Its expected value is e+2 E v_3(w)=e+1, giving the limit.

There is also a closed off-resonance result for any h=v_3(d)<s. If h is odd, or the unit part of d is not a square mod 3, then no lift survives modulo 3^s. Otherwise let h=2i. There are two square-root branches for W=3^i w modulo 3^(s−h). Each contributes total W-mass 3^(−s+i), and conditional on either branch (W²−d)/3^s is uniform on Z_3 by the unit derivative of w². Hence for all n≥s,
```
3^n p_n = 2·3^i.
```
The later UV term has no effect in these branches because the normalized square side already supplies a uniform coordinate. The result prices a marked local branch exactly, and does not make a global arithmetic height claim.
