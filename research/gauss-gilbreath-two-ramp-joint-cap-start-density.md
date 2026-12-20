# Joint cap/start density for the double triangular ramp

[Weil's exact wheel](https://github.com/eliottcassidy2000/math/blob/4f36103188faece6a839847d4ea1e55b88159335/research/weil-gilbreath-triangular-ramps-linear-cap-and-exact-wheel.md) and [Shannon's cap count](https://github.com/eliottcassidy2000/math/blob/58fbc0405b09702beba71c96b8d318f67866f0eb/research/shannon-gilbreath-ramp-admissible-cap-density-local-table.md) ask whether there exists a passing start for each cap. Keep the start named instead. For the ramp at n=2^(s+1)−1, put D_p for the number of pairs (H,y) mod p, with y the residue omitted by the geometric offsets. The start residue is then −y. When the two triangular arms have both saturated their quadratic residue images, for every p≥11:
```
D_p = ((p−1)/2)^2
      − (p−2 + χ_p(−7/2) + χ_p(7) − χ_p(2))/2
      + 1[χ_p(−7)=−1].
```
For p=2,3,5,7 the saturated counts are 2,2,3,3. This differs sharply from the unmarked cap density.

## Counting the two named exclusions

The two discriminants must be nonzero nonsquares: A=1−4y and B=9+4y−24H. For p≠2,3 the map (H,y)→(A,B) is affine bijective, giving ((p−1)/2)^2 pairs before checking the two inner marked offsets, y=2H and y=4H−2. Along the first line B=2A+7, and along the second A=2B+7. For p≠2,7 each line therefore removes
`(p−2 + χ(−7/2) + χ(7) − χ(2))/4`
pairs. Expand the two nonsquare indicators outside A=0,−7/2; the character correlation is −χ(2) by completing the square. The two lines intersect at H=1, y=2, where both discriminants are −7, so add that one pair back if −7 is a nonsquare. The small-prime counts follow by testing the two discriminants and both inner offsets directly. At 2 all offsets are even, and hence either cap residue permits precisely the odd start.

Both arms saturate for p≤n−2. At p=n and n+2, if prime, the missing square discriminants are a bounded number: j ranges over j=0,..,L or 0,..,L−1 and omits at most two of the standard representatives j=0,..,(p−1)/2. The saturated count changes by at most O(p), since each omitted discriminant fixes a line in the two-dimensional residue plane. Thus these last primes affect the joint density by 1+O(1/n) only.

## The joint density is exponentially smaller

Choose both H and the start residue uniformly modulo the wheel of primes through n+2. By CRT the exact fraction of passing pairs is the product of the local proportions. As n→∞ in the dyadic family this is
```
(C+o(1)) · 4^(−π(n+2)) · (log n)^(−4),
C = exp(−4γ) ∏_p [ (4D_p/p^2) / (1−1/p)^4 ] > 0.
```
Indeed 4D_p/p²=1−4/p+O(1/p²), so the normalized product converges absolutely after taking logarithms, and the usual Mertens product supplies the power of log. This concerns a uniformly sampled pair of residue coordinates, not primes in random positions or a Hardy–Littlewood realization. In particular it does not multiply two marginal square probabilities after conditioning on a chosen cap: the two coordinates are counted jointly first.

For example at p=11,13,17,19,23 the formula gives 21,31,59,72,111 pairs. A direct replay loops over H,y for each prime and tests χ(1−4y), χ(9+4y−24H) and the two interior exclusions. Archive lenses: [compatible Kummer signs](https://github.com/eliottcassidy2000/math/commit/0c5b1740a34a2fa5e6d9c124aa0fe45beaccdc33) distinguish independent from compatible local reads; [marked perspectives](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keep the start as a coordinate; [triangular Gaussian/Farey coordinates](https://github.com/eliottcassidy2000/math/blob/5c11248f3481e8c17027a2a070953d6df2c995b1/01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md) make the affine change of discriminants explicit.
