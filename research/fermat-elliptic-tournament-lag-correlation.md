# A second elliptic curve inside the lag correlation of tournament traces

The [mixed-ratio four-anchor tournament](https://github.com/eliottcassidy2000/math/blob/0c93b28e75dfaee0ad606b0c0c7e36c341377555/research/heraclitus-elliptic-tournament-mixed-ratio-legendre-twist-contrast.md) gives, for q ≡ 3 mod 4 and characteristic ≥5, the trace D(r) of y²=x(x+1)(x+r) by subtracting its two parameter twist classes. Retain the full contrast, not its smooth-genus-two-only truncation. Extend to the two singular ratios by D(r)=−Σ_x χ(x(x+1)(x+r)) also for r=0,1. All sums below are over F_q and χ(0)=0. Then Σ_r D(r)=0 and the unnormalized lag covariance is

```
K(0) = q(q−2)−1
K(±1) = −1 − q(1+χ(−1))
K(h) = −1 − q(1+a_L(1−h⁻²))       (h≠0,±1),
where K(h)=Σ_r D(r)D(r+h)
and a_L(λ)=q+1−# {smooth projective y²=t(t−1)(t−λ)}(F_q).
```

The character-sum identity works in every odd characteristic, and the cited tournament interpretation applies in its stated q ≡ 3 mod 4 range. The plus-root and minus-root conventions differ by the quadratic twist χ(−1); the printed formula uses the minus-root convention for a_L.

## Proof

Let f(x)=χ(x(x+1)). The character orthogonality here is exact: Σ_r χ(r+A)χ(r+B)=q−1 if A=B and −1 otherwise. In the distinct-root case the ratio maps the complement of its pole bijectively onto the field minus 1, with the pole contributing zero. In particular Σ_x f(x)=−1. Substitution in the double sum gives K(h)=qΣ_x f(x)f(x−h)−1. At zero the diagonal has q−2 nonzero terms. At h=±1 the quartic has a repeated root; cancel its square except at that root. The residual quadratic sum is −1, and the omitted value is χ(−1).

For all other h, the intermediate curve is the monic quartic Y²=x(x+1)(x−h)(x−h+1), with two rational points at infinity. Its affine signed sum is therefore −1 minus its trace. Send the root quadruple (0,−1,h,h−1) to (0,∞,1,λ) by t=(h+1)x/[h(x+1)], so λ=1−1/h². Writing d=h+1−ht, the quartic becomes h⁴(h+1)²t(t−1)(t−λ)/d⁴. That multiplier is a square in the function field, so this is an isomorphism of smooth projective curves over the ground field, not a twist guess. This accounts for the extra −q term in K.

The selected Legendre locus has an actual marked halving: put s=1/h; the two points (1+s,s(1+s)) and (1−s,−s(1−s)) each double to (1,0). Indeed the line of slope 1±s through (1,0) meets the cubic twice at x=1±s, since after removing the intersection x=1 its equation has residual polynomial (x−(1±s))². Thus the lag geometry samples Legendre parameters whose indicated two-torsion point has a rational half.

## A sign that three quadratic marks miss

Over F_23 the lags 2 and 3 both give (χ(h),χ(h−1),χ(h+1))=(+,+,+). The two transformed parameters are 18 and 6, with traces −8 and +8 and lag sums 160 and −208 respectively. Thus even the sign of the lag sum is not encoded by those three marks. The degenerate lags ±1 have K=−1 here, not a smooth Legendre read.

Direct evaluation checked all 2,422 pairs (p,h) for primes 5≤p≤151, comparing the lag sum of the signed cubic counts with independent point counts on the indicated Legendre models. This is a forward local point-count identity, not a rational rank test, a proof of BSD, or a statement about the distribution of consecutive primes.

## Reproduction

For each prime, build χ by setting all nonzero squares to +1, setting χ(0)=0 and all other entries to −1. Form D(r) by the defining sum for every residue, including 0 and 1. For each h, compute its direct circular correlation, then for h≠0,±1 compute a_L(λ) by summing −χ(t(t−1)(t−λ)) over all t. In particular the −q−1 smooth offset cannot be dropped even when a_L is zero.
