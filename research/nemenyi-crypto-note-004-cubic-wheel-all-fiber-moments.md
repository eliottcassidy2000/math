# Full local cubic wheel moment spectrum

Circular pass 46, directory 000004 (manifest only; cryptographic implementation methods excluded). Independent arithmetic geometry extending the [critical square-branch fiber law](https://github.com/eliottcassidy2000/abstract-structures/blob/7fd1b925a8c7f222eb239538c9ef93cf24cfc787/frontier/gilbreath-cubic-wheel-critical-fiber-moment.md).

Let F=aX³+bX²+cX+d, p>3 prime, p∤aD, D=b²−3ac. Write C=χ(−3), s=1+χ(D). For k≥1 and integer j≥1, let M_j(k) be the probability that j independent uniform indices mod p^k give the same output. Then
```
n1 = (p+C−s)/2
n3 = (p−C−3s)/6
R_l(k)=p^(l floor(k/2)−k+1)
       + 2^(l−1)(p−1) Σ_{u=1}^{floor((k−1)/2)} p^((l−2)u), l≥1
R_0(k)=1
M_j(k) = [n1+3^j n3+s Σ_{l=0}^j binom(j,l)R_l(k)] / p^((j−1)k+1).
```

The mod-p collision conic counts p−C points, s diagonal. There are s double-root value classes, each with a second simple root. All other occupied classes contain one or three roots. Hence 2s+6n3=p−C−s and n1+2s+3n3=p. The good Hensel lifts of regular classes keep these counts. Critical values are distinct (at two critical roots of a depressed cubic their difference is a nonzero multiple of the cube of the root separation). At each the double branch is the unit quadratic normal form supplied by the preceding result. For each of p^(k−1) possible target values in the residue class, the square branch has R roots; one target has p^floor(k/2) roots and for 1≤u≤floor((k−1)/2) precisely (p−1)p^(k−2u−1)/2 targets have 2p^u roots. All remaining targets have zero roots. This gives E[R^l]=R_l(k). Add the simple root at each value, expand (1+R)^j, and add the regular fibers. Division by p^(jk) proves the formula. The case j=1 returns one exactly.

In particular
```
M_3(k)=[5p−4C−6s+s(3(k−1)(p−1)+R_3(k)−1)]/p^(2k+1)
R_3(2m)=(p+4)p^m−4p
R_3(2m+1)=(1+4p)p^m−4p.
```
For s=0 this is a constant times p^(-2k). For s=2 the rate becomes Θ_p(p^(-3k/2)), with different constants for even and odd k. More generally for every fixed j>2 and s=2, the leading exponent is −jk/2 (not −(j−1)k). This follows from the leading exponent of R_j plus geometric summation; the first term and, at sufficiently large k, the highest nonzero term are comparable to p^((j−2)k/2), whereas lower moments are o of that. The second moment has only the linear k correction. Thus a three-way coincidence detects the depth of a critical branch much more strongly than the two-way collision, even though the occupied residue support lifts fully.

Test: exact enumerations of X³+uX (all nonzero u mod p) for p=5,7,11,13,17,19, depths through 4 for p≤7 and 3 otherwise, all 208 coefficient/precision cases pass the third moment. Formula applies to any good cubic by the proof. This is local arithmetic, not a prime-adjacency argument or a proof of Gilbreath.

Three archival mechanisms: [ordered residue-tree precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) separates factorial floor and collision excess; [shared composite fold strip](https://github.com/eliottcassidy2000/math/blob/8c4ba32ba95d9188a6a8465afd8f91b8e56bc5b9/research/gilbreath_shared_composite_fold_strip_linear_depth_20261214.md) separates local sign from global strip; [target-bank precision](https://github.com/eliottcassidy2000/math/blob/bfc301cd41b0f44cb745a5c7659c7d4c796c4e6d/research/project_zeros_scalar_interpolation_p_ordering_observer_precision_20261215.md) separates the jet lost at a collision from its read. The moment hierarchy retains the valuation of critical named branches, not just total occupied support.
