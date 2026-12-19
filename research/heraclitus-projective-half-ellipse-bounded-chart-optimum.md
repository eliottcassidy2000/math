# An asymptotically optimal tight frame cannot hide logarithmic radial mass in its outliers

The [tight-frame lower bound](https://github.com/eliottcassidy2000/math/blob/d55dbdd2d34b46c960950a3cb2dcdebd3b1abfea/research/erdos-absolute-shtuka-projective-tight-frames-outlier-stability.md) shows that a small set of outliers cannot *improve* the half-disk coefficient. The new point here is the converse quantitative cost: for frames attaining that coefficient in a tight sequence of integral charts, the outliers' normalized logarithmic lengths must be uniformly integrable. A vanishing exceptional fraction can spoil optimality even if it is invisible to weak convergence.

## Statement

For N distinct primitive projective vectors in an integral unimodular chart, write r_v=|v|/√N and
```
E_N = (2/N²) log(product of absolute pair determinants) − log N,
β_N(C) = N^(-1) # {v : r_v>C},
T_N(C) = N^(-1) sum_{r_v>C} log r_v       (C≥1).
```
Fix a radius C₀≥1 whose core has at least aN vectors eventually for some constant a>0. For each fixed C≥C₀, along subsequences with β_N(C)→β<1,
```
liminf [E_N − a T_N(C)] ≥ c_disk − K(C₀) β − K' β²,
c_disk = log(π/6)−1.
```
The constants are independent of C. (Changing them absorbs the uniformly O(β) term β² log β and the effect of the inside fraction.) In particular, if the charts are empirically tight and E_N→c_disk, then lim_(C→∞) limsup_N T_N(C)=0. This requires tightness in the *same* chart sequence in which the logarithmic moment is read, not unrelated recalibrations for each cutoff.

## Keeping a definite part of the positive cross-energy

For an outside v with r=r_v>C and every w in the fixed C₀-core, set d=|det(v,w)|. The deficit from the length term log r is measured by log⁺(rN/d). For δ in (0,1), the points satisfying d≤δ rN lie in a strip of half-width δ√N, intersected with the C₀√N disk. Counting the unit squares centered at such lattice points bounds their number by K(C₀)(δN+√N+1). Since d is a positive integer, integrate this bound with δ=e^(−s) only up to log N+log r. It follows that
```
sum_{w in fixed core} log(d/N)
  ≥ (n₀ − O_C₀(√N)) log r − O_C₀(N + √N log N),
```
where n₀ is the fixed core size. The error proportional to log r was absorbed into the coefficient of log r, so this holds even for arbitrarily long integral vectors. For all other inside w, in the C√N disk, use the ordinary negative-only strip from the tight-frame proof: d≤δN implies half-width ≤δ√N/C, so there are O(δN+C√N+1) such points, with absolute leading constant. After integrating up to log N, that part costs at most O(N+C√N log N) per outside v. Thus the normalized cross contribution is at least (2a−o(1))T_N(C)−O_C₀(β_N(C))−o_C(1). The tail may be arbitrarily large, so simply replace its coefficient by a for sufficiently large N, rather than discarding the coefficient error additively.

For the inside pairs use the [bounded-scale theorem](https://github.com/eliottcassidy2000/math/blob/b376294ab464faff98a6c11f0321ce984466840a/research/absolute-shtuka-projective-continuum-disk-optimality.md) on the retained (1−β)N vectors. Their centered contribution is at least (1−β)²[c_disk+log(1−β)] in the limit. Outside–outside pairs need no real radius bound: apply the [balanced local product estimate](https://github.com/eliottcassidy2000/math/blob/adcc06e29aa8a1e6906698d30cbc1adb17ab3f1b/research/absolute-shtuka-balanced-local-product-second-order-constant.md) at size m=β_N(C)N, giving β²(log β−O(1)), with the continuous value zero at β=0. The diagonal normalization correction is −log(N)/N. This proves the claimed lower bound. Tightness makes limsup β_N(C)→0, so under optimality every logarithmic tail tends to zero.

## A sharp scale check with one vector

Take N−1 primitive half-disk directions and append v=(⌊exp(tN)⌋,1), for fixed t>0. Choose signs so all second coordinates are nonnegative. Apart from at most one horizontal primitive representative, each old w=(x,y) has 1≤y=O(√N) and |x|=O(√N), so log|det(v,w)|=tN+O(log N) uniformly. The horizontal factor, if present, is 1. The empirical law still converges to the same disk, but E_N→c_disk+2t, not c_disk. A vector of length exp(o(N)) in this example contributes no fixed defect. Thus radial logarithmic mass really can distinguish two sequences with the same tight weak limit.

This does not imply tightness of unrestricted optimal frames or address escape to a bounded number of lattice rows. The older [Gauss chord/Collatz wedge](https://github.com/eliottcassidy2000/math/blob/fe2bbe5b57ce86bcb23b9251b133987e14af3806/research/fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md) keeps a radial boundary mark; here the relevant extra mark is a normalized logarithmic tail, not another count of angular cells.
