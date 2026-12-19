# The uniform-target density has an exact rescaling law and an inverse-square tail

Extend [Euler's exact second moment](https://github.com/eliottcassidy2000/math/blob/39765fc9ea5e628389834b976b94cf3b4f86b99c/research/markoff-dyadic-delayed-plane-density-second-moment.md) for the [marked dyadic triangular polynomial](https://github.com/eliottcassidy2000/math/blob/54f838f2e3233270afdb8bd12659e2bf2553a5b1/research/markoff-hurwitz-actual-dyadic-square-product-chart.md). Let X_(s,n) denote the random normalized density C_(s,n)(D) of W²−2^s UV=D modulo 2^n, when D is uniform. Write X_s for the limiting-depth density at Haar-uniform D.

For n≥s≥3 the exact law is
```
law(X_(s,n)) = (5/8)δ_0 + (1/8)δ_4 + (1/4) law(2 X_(s−2,n−2)).
```
The same identity holds for X_s. As s→∞, even with n≥s varying arbitrarily, the densities converge in total variation to the discrete law
```
Pr(X=0)=5/6,
Pr(X=4·2^j)=4^(−j)/8  for j=0,1,2,… .
```
If J=floor((s−1)/2), the total variation error is at most 4^(−J). In particular P(X≥4·2^j)=4^(−j)/6. The normalized density therefore has an inverse-square tail on its dyadic ladder. The exponential worst case and the linear second moment come from a small proportion of targets, rather than from the typical target.

## Proof by the two-digit address

If 4|D, W must be even. Write W=2w, divide the congruence by 4, and replace D by D/4. Haar mass falls by 1/2 while the normalization gains 4. The conditional value is therefore 2 C_(s−2,n−2)(D/4); the divided address remains uniform. Targets of valuation one give no solutions since the plane term vanishes modulo 4. For odd D the plane term vanishes modulo 8; density zero unless D≡1 mod8. In that class the exact square probability at every modulus i≥3 is 2^(2−i). Conditioning on U shows the finite product average has normalized value 4 at every n≥s: the square density is already 4 at scale s and every translated target D+2^sUV has the same residue mod 8. Odd square units occupy mass 1/8, leaving the stated mass 5/8 at zero before recursion. The same calculation works at infinite depth.

Iterating J times leaves mass 4^(−J) at a scaled base law with s=1 or 2, and gives the remaining atoms explicitly. The limiting geometric series yields the display and the total variation bound. This also makes clear why the mean of the limiting law is still one: summing (4·2^j)·4^(−j)/8 gives one.

## All positive moments

For every real p>0,
```
E X_(s,n)^p = 2^(2p−3) + 2^(p−2) E X_(s−2,n−2)^p
```
and likewise at infinite depth. Iterating gives an exact finite geometric sum plus the base moment with delay 1 or 2, which can be read from the [square gate](https://github.com/eliottcassidy2000/math/blob/77731ccb84d7346ae3254999a385afe31c082d1c/research/markoff-local-square-product-dyadic-gate.md). The base moments are bounded above and bounded away from zero for every fixed p>0 uniformly over n≥s=1,2: those densities are bounded by their limiting maximal square-register bounds plus a uniformly bounded terminal term, and have mean one. Hence, uniformly for n≥s:
- p<2: the moments converge to 2^(2p−3)/(1−2^(p−2)).
- p=2: each delay step of two contributes exactly two units of second moment; this recovers the linear term in Euler's formula, with its constant fixed by the depth-1 or depth-2 base register.
- p>2: the moments grow on the precise exponential scale 2^((p−2)s/2), with bounded positive prefactors depending on parity and the base depth.

The [Ferrers residue tree](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) suggests dividing a digit prefix only when it genuinely survives; the [Collatz two-halving carry chart](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) suggests tracking the price of the two-level restart; the [Cayley principal-unit filtration](https://github.com/eliottcassidy2000/math/blob/c4e837847694e7ae4283a45ebdc718db623ccb7a/research/beal-cayley-zeta-blind-p-primary-jacobian-jets.md) separates what is typical from a thin marked local branch. This is a uniform target law in the normalized local chart, not an average over global integer solutions.
