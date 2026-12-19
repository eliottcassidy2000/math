# The exact bidirectional denominator spectrum of a marked return

Let A have sorted Smith exponents a_1,…,a_r, successive gaps d_j, and spread e=Σd_j. For B∈GL_r(Z_p) let h(B) be the minimum exponent clearing the denominator of ABA^(-1). Put
```
S(h)=Σ_j min(d_j,h).
```
The [inverse budget](absolute-shtuka-marked-return-inverse-denominator-sharp-gap-budget.md) gives h(B^(-1))≤S(h(B)). The exact joint spectrum, for the same named Smith lattice, is
```
(h,k) occurs  iff  0≤h,k≤e  and  max(h,k)≤S(min(h,k)).
```
This is a support classification, not a probability formula.

## Realizing exact pairs rather than budgets

Suppose h≤k. If h=k>0, a single top-right shear with coefficient p^(e−h) gives both exponents; use the identity for h=k=0. If k>h, choose b_j∈[0,min(d_j,h)] with sum k and take the consecutive upper chain from the inverse budget construction. Its forward exponent is at most h. Add a direct corner shear in the (1,r) entry of B with coefficient p^(e−h). The new entry forces the forward exponent to be exactly h. In the inverse that corner contributes just the negative direct shear and the old product along the full chain; the two terms have distinct denominator exponents h and k, so cannot cancel. All shorter chains are unchanged. Therefore the inverse exponent stays exactly k. The case h>k follows by inverting. The necessity is the earlier inverse theorem in both orientations.

## Counting and sharp asymmetry

There are exactly
```
e+1 + 2 Σ_(i<j) d_i d_j  =  e+1+e²−Σ_j d_j²
```
possible ordered pairs. Indeed there are e+1 diagonal pairs, and S(h)−h choices strictly above the diagonal for each fixed h. Summing the clipped gaps gives the formula. In particular the count is independent of the order of the gaps and the prime. For fixed spread and fixed number of Smith stages, it is largest exactly when the integer gaps are as equal as possible: moving one unit from a larger gap to a smaller gap that differs by at least two decreases the sum of squares. This is the direct quadratic analogue of the [marked-circle equal-spacing comparison](tournament-clock-band-edge-resistance-precision-and-noise.md), not an identification of its probe laws.

The largest directional asymmetry is e−max_j d_j. The largest gap contributes at most h to S(h), leaving at most the sum of the others, and taking h=max_j d_j attains this bound. For example gaps (4,3,3,2,1) have spread 13, sum of squares 39, and exactly **144** distinct forward/inverse depth pairs. That count is a consequence of the gap law, not a transport claim about other occurrences of 144.

This is a single ordinary integral chart; no arithmetic Frobenius lift or absolute shtuka is constructed.
