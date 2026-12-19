# Free-norm joint Pollock fibers: linear moment growth at 2 and 3

The [split-prime free-norm chart](https://github.com/eliottcassidy2000/abstract-structures/blob/8771a1cd9a6878b7c3e9c1eb214d16b31bf75cd0/concepts/pollock-local-vs-global/shared-target-free-norm-all-moments.md) has worst-depth L^r norms of order r². At 3 this falls to order r, with sharp linear constant 4/(3e log 3). At 2 it is also linear, with constant 3/(e log 2) for the **actual target-pair density**, measured against the full uniform target square (not conditioned on the compulsory factor 4).

Sample a,h uniformly and independently in the local integers; sample (x,y) independently at 3, and sample uniformly in the same-parity lattice at 2. Project actual target pairs to p^k, taking the extra input digit of h into account. Let F_k be their density relative to uniform pairs. Then
```
lim_(r→∞) (1/r) sup_k ||F_k||_r
  = 4/(3e log 3) at p=3, and 3/(e log 2) at p=2.
```
All norms here are for the free marked norm model; they do not count exact-height representations.

## Norm density and the center layers

Use the [corrected shared chart](https://github.com/eliottcassidy2000/math/blob/ab3955c79f91c2c38f336fecec36fe0ab225dd9e/research/cauchy-pollock-shared-five-corrected-variable-norm-local-image.md) with h=O−4T and D=T−(h³−h)/6. Write P=19a²−8ha+h², so D=a(Q−4P).

At 3 the two terms x² and 3y² have distinct valuation parities. To get valuation at least j requires v₃(x)≥ceil(j/2) and v₃(y)≥floor(j/2), an event of probability 3^(-j). On valuation j the leading norm unit is always 1 modulo 3. Every higher digit is uniform within that cylinder: for j even, divide out the prescribed powers and vary the unit x after rescaling; for odd j vary the rescaled unit y. The square map has unit derivative at those points. Thus the normalized norm density modulo 3^l is 2 when the nonzero norm's leading digit is 1, zero for leading digit 2, and 1 at zero.

At 2 let N=Q/4, the norm of the uniform Eisenstein integer (x+y√−3)/2. The norm valuation is even because 2 is inert. At valuation 2j the units are uniform: on units, varying the next coefficient digit changes the next norm digit by the residue-field trace, which is onto. Equivalently in basis 1,ω the form is u²−uv+v² and at least one partial derivative is odd at each nonzero binary pair. Thus the normalized density of N is 3/2 on nonzero residues of even valuation, zero on odd valuation; the zero atom has normalized density 1 or 1/2 depending on precision.

Fix h and let V=D at 3, or V=D/4 at 2. A center of valuation t can contribute only when p^t divides V. Its conditional output density is bounded by p^t times the maximum norm density (2 or 3/2); averaging over the center multiplies by (1−1/p)p^(−t). Hence each layer contributes at most B=4/3 at 3 or B=3/4 at 2 to the normalized V density. The zero center at finite precision adds at most one. At 2, passing back from V to D multiplies normalized density by 4, so use B=3 for target pairs.

These upper coefficients are simultaneous lower coefficients on a positive-measure box: take h a unit and V divisible by p^m. For every center valuation 1≤t<m, the norm demanded by V/a is a unit. At 3 it is 1 mod 3 because 4P≡h²≡1; at 2 the requested N is odd. Each layer therefore supplies the maximum. At 2 the D box occupies a further fixed factor 1/4 of the target space, irrelevant to the limiting moment constant.

## Registration and sharp tails

The map (T,O)↦(h,T) is invertible integrally. Conditional on the registered h mod p^k, the output density is the average of the fixed-h densities for its p lifts mod p^(k+1), because the division by 6 in (h³−h)/6 needs one extra digit at 2 and 3. Those shifts preserve the discrepancy residue mod p^(k−1). At 2 after dividing the discrepancy by 4 they preserve V mod 2^(k−3). Thus the same lower boxes work for every sufficiently deep k, and the upper bound for the supremum of tail probabilities also follows by applying the pointwise layer bound at the common truncated valuation, losing only a bounded number of top layers.

In detail, with B=4/3 or 3 as above, there are constants c,C>0 such that for all m≥1 the supremum over k of Pr(F_k≥Bm−C) is bounded above and below by constant multiples of p^(−m), after shifting m by a fixed constant if needed. The upper bound is the geometric measure of the divisibility cylinder, and the lower bound uses the h-unit box at sufficiently deep precision. Integrating either tail bound compares the r-th moments with an exponential random variable of rate log(p)/B, up to bounded shifts and fixed measure factors. Stirling's formula yields the stated sharp linear constants. The difference from the split case is that its norm is a product with unbounded logarithmic density, whereas here the norm itself has bounded density.
