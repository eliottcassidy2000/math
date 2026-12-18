# Fixed physical peak gives a logarithmic, not bilinear, phase count

[Euler's inverse-square resource tilt](https://github.com/eliottcassidy2000/math/blob/097d72389053aae4a45f795d3ba843852b8207f6/research/gilbreath-rational-phase-joint-height-drift-square-tilt.md) applies when the peak is large compared with drift. At the other extreme, **every fixed feasible peak bound Y has an eventual phase count C_Y(log X)^r+O_Y((log X)^(r−1))**, with C_Y>0 and r determined by a finite residue calculation. The count is over distinct reduced signed phases from any of the 64 admissible masks and over physical drifts at most X. It is not an actual-prime counting law.

## Finite strata and exact coefficient

There are finitely many triples (mask,U,V) with distinct positive even heights ≤Y. For a triple put δ=V−U and B=8U+wδ, its initial block sum. Whenever h is admissible, every prime dividing h divides B. Thus for fixed reduced phase a/b=δ/h, the signed a belongs to a finite divisor set, and h=k b with k=δ/a a fixed positive integer for that triple. Group by signed a and by the exact support P of b. Write b=∏P p^e_p with independent positive integer exponents. Exclude any prime dividing a from P. This disjoint classification counts phases without multiplying by the number of tapes that realize them.

At primes dividing h, the flat wheel depends on the given triple and on which primes are in the support of h=kb, not on the magnitudes of exponents. At others, the finite quadratic bank depends only on the exponent vector modulo
```
L = lcm{p−1 : p≤600000, p prime}.
```
One may drop from this lcm primes with identically nonempty quadratic support for the masks under consideration. Keep only the exact admissible residue classes of that exponent product for each (a,P); if several physical triples realize the same class, record the smallest k. This gives a finite disjoint union with b≤X/k and all e_p positive in one residue class modulo L. Cofactors and flat saturation have already been incorporated.

For a stratum with r=|P|≥1, the count is the volume of the positive logarithmic simplex Σ_P e_p log p≤log(X/k), divided by L^r, with error O_Y((log X)^(r−1)). Cover by cubes of side L: only cubes in a bounded-width neighborhood of the sloping or coordinate boundary contribute to the error. The leading coefficient of each stratum is therefore
```
1 / (r! L^r ∏_(p in P) log p).
```
The maximal nonempty r supplies the exponent, and summing the coefficients of those strata gives C_Y. Zero-dimensional strata contribute only constants. This is an exact finite prescription rather than a claim that a raw rectangular primitive-fraction box remains valid in this regime.

## At the sharp peak 18

The only pair is (12,18), in masks 23 and 232, and h has the form 2^α3^β5^γ with α,β,γ≥1. Each sign gives a one-to-one map h↦±6/h. The [actual finite bank for those masks](https://github.com/eliottcassidy2000/math/blob/572182fe2ac12eb611305b61dd380e9575fba742/research/gilbreath-rational-phase-always-lifts-and-intermediate-frontier.md) reduces L to **141267168199357200** (lcm of p−1 for the 31 relevant primes). Let R_± be the number of residue triples in (Z/L)^3 whose signed phase passes that 31-prime bank. Both are positive by the [explicit two-sign drift witnesses](https://github.com/eliottcassidy2000/math/blob/83e4bcd4197e318407038fefe14c54724bdce2ee/research/gilbreath-minimal-smooth-drift-at-height-18.md). Hence the phase count at peak 18 is
```
(R_+ + R_−)/(6 L³ log 2 log 3 log 5) · (log X)³ + O((log X)²).
```
One should not equate these two residues just by reflecting signs. Already at prime 71, the orders of 2,3,5 are 35,35,5, while −1 is a nonsquare. The exponent group reaches only the 35 squares, and multiplication by −1 gives the other coset, not a common exponent translation. Of these cosets the five-shift test accepts respectively 30 and 32 residues. This last census comes from trying all 70 nonzero D, and for each trying x in F_71 against the five shifts (0,−7−8D,−12−16D,−15−24D,−16−16D). It proves a local asymmetry, not an inequality between the two global R counts.
