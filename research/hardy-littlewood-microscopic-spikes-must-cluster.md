# Sharp microscopic moment escapes must cluster spatially

The [higher-moment spike law](https://github.com/eliottcassidy2000/abstract-structures/blob/76194a05f7fd5800f1ea7c5d5bfadeecb4672204/abstract-concepts/hardy-littlewood-microscopic-higher-moment-spike-law.md) fixes the asymptotic density and height of high blocks. It also has a spatial consequence. At every fixed 2/3<μ<1/sqrt(2 log 3), a near-optimal moment escape cannot distribute those blocks as isolated spikes or as bounded-length runs.

Use the previous cyclic tape notation, with score f_j=(j/(2μ²))exp(−j/(2μ²)), ceiling F=2f_1/3 and deficit D. Mark sites whose count is at least A≥2. Let q be the marked density, and let b be the number of maximal marked runs divided by the tape length, assuming at least two surviving low sites. Then for a constant c_μ>0,
```
D ≥ F q + c_μ b − 3q f_A.
```
This refines [pure deletion accounting](https://github.com/eliottcassidy2000/math/blob/2425fca6e0e69f449afeedcb9520e958f2c5b51f/research/hardy-littlewood-microscopic-moment-gap-sharp-constant.md), which did not charge the interfaces.

## Proof: a seam has to spend a credit

Delete the marked sites and keep the remaining sites in cyclic order. Let N' be the shortened length and D_c its deficit at the same μ. Each marked run becomes a distinct gap between consecutive low sites on the shortened tape. Call a shortened-tape site good if its actual pool cardinality is exactly one. Two elementary estimates in the shortened tape will be used:

- The number of positive sites that are not good is O_μ(N'D_c). In fact, if p_c is positive density, the [clipped envelope](https://github.com/eliottcassidy2000/math/blob/bd9c798c9ee4ce1e3c213cf826bcadd0b89c5f17/research/hardy-littlewood-one-hit-sharp-microscopic-scale-fence.md) gives |p_c−2/3|≪_μ D_c, and each such site loses at least f_1−f_2 against the hypothetical score f_1 at every occupied site.
- The number of consecutive-zero pairs is O_μ(N'D_c). In the clipped tape let z be the zero density and b_1 the one-hit density. Each consecutive-zero pair fails to make one of the two possible predecessor charges to its second zero, so their density is ≤2z−b_1. The binary charge identity, together with |z−1/3|≪_μ D_c and the fact that clipping improves the score, bounds this expression by O_μ(D_c).

Look at the two sites immediately before each inserted gap in the shortened tape. If both are zero the gap charges a consecutive-zero pair, at most once. If there is a positive site but no good site, charge a positive nongood site, at most twice. Otherwise it charges a good site, at most twice. Let G be the number of good sites in the shortened tape whose old forward window touched a marked site. Both sites just before any such gap had windows touching some marked site, even if another gap lay in between. Thus, for the original length N,
```
N b ≤ C_μ N' D_c + 2G.
```
An old report untouched by the high sites survives unchanged in the shortened tape. All touched old reports have score at most f_A, or zero, and there are at most 3qN. The shortened tape additionally includes the G good reports of score f_1 that were not among the untouched old reports. Thus
```
N D ≥ N q F + N' D_c + f_1 G − 3 N q f_A.
```
Combining the two inequalities yields the claimed c_μ bound. Constants can be chosen uniformly on compact subintervals of the intermediate range.

## Consequences for optimal tapes

For fixed p>1, set a=(K/(μ−2/3))^(1/(p−1)) as in the higher-moment law and take A=ceil(sqrt(a)). Near optimality gives D∼F(μ−2/3)/a and q∼(μ−2/3)/a. Since f_A→0, the extra bound forces b=o(q). For each fixed L, at most LbN marked sites can lie in runs of length ≤L. A uniformly chosen marked site therefore lies in a run whose length tends to infinity in probability. This does not force one spatial segment: several separated long segments can achieve the leading constant. It does rule out any fixed cap on run length at leading order.

The [overlapping Gilbreath exits](https://github.com/eliottcassidy2000/math/blob/bbd1f740f3e7ae1df01318afaa00055343e28a32/research/gilbreath_joint_rib_exit_cut_overlapping_prime_runs_20261214.md) motivate charging a marked interface at bounded multiplicity rather than counting every witness repeatedly. The [marked pentagon compression](https://github.com/eliottcassidy2000/math/blob/bbd1f740f3e7ae1df01318afaa00055343e28a32/research/hardy-nemenyi-marked-pentagon-tournament-compression-forest.md) motivates keeping the deleted seam named. The [actual-prime sparse hot-fault sieve](https://github.com/eliottcassidy2000/math/blob/bbd1f740f3e7ae1df01318afaa00055343e28a32/research/cauchy_gilbreath_actual_prime_sparse_hot_fault_sieve_20261214.md) studies an independent arithmetic occurrence upper bound; it does not assert these optimal twin-block clusters occur.
