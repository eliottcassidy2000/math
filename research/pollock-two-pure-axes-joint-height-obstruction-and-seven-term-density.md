# Pure dyadic and ternary centers together cannot close the seven-octahedral chart

For the reflected three-pair octahedral chart
```
N=6O(m)+4m Q+O(r),  Q=u₁²+u₂²+u₃²,  |u_i|≤m−1 ,
```
there are arbitrarily large short height windows in which **more than 75.3%** of targets fail if the allowed center is *any pure power of two or any pure power of three*. This is an obstruction on the union of both families, with no independence assumption. It does not rule out mixed smooth centers, different reflection centers within one sum, or any unrestricted representation.

There is also a constructive result: in the normalized height-16 windows of the [pure ternary selector law](https://github.com/eliottcassidy2000/math/blob/1bb487f605ef78aea45c50e71196f7ef8f78af1a/research/pollock-ternary-centre-three-selector-geometric-law.md), at least **42.67%** of the targets have seven **distinct positive** octahedral summands using the specified ternary center, asymptotically. Unlike the obstruction, this lower bound passes from the singleton to the actual square-box lift.

## Synchronize the height thresholds, not the congruences

There are unbounded A=3^s and D=2^r with D/A→1, by irrationality of log 3/log 2 and elementary approximation by multiples. Let Z=max(A,D), and take the height window [4Z³,4Z³+floor(Z^(5/2))]. The centers A,D are both at relative height 4+o(1). Whenever either is usable, the unpaired index is o(Z) because 6O(m)=4m³+2m and N−6O(m)=o(Z³). Thus these two centers supply o(1) of the targets: the singleton can name only o(m) residues modulo 4m. Larger powers of either base are impossible already by the height of the pairs.

For lower rungs m=A/3^j or D/2^j, with fixed j≥1 and b=3 or 2 respectively, the relative height tends to x=4b^(3j). Ignoring every obstruction other than the physical integer range, the singleton interval has asymptotic length m·W(x), where
```
W(x) = [3(x−4)/2]^(1/3) − [3(x−16)/2]^(1/3).
```
Each possible singleton names at most one residue modulo 4m, so the upper fraction for that rung is W(x)/4. The limsup of the upper fractions for all lower rungs is at most
```
Σ_(j≥1) [W(4·8^j)+W(4·27^j)]/4 < 0.247.
```
Justification of the tail is important. Throughout the window all lower-rung singletons are ≫Z because m≤(1/2+o(1))Z, even at maximum radius. Therefore O′(r)≫Z². For m≥Z^(3/4) the number of possible r for the whole window is O(1+(H+m³)/Z²). Summing the resulting residue fractions below a fixed rung cutoff contributes O(Σ(m/Z)²)+o(1); the incomplete-period errors are O(Z/H). For m<Z^(3/4) count actual r and then Q instead, giving O(Σ (m²+H m²/Z²+m⁵/Z²))=o(H). These bounds justify summing the fixed-rung limits; no unproved distribution assertion about r is used.

For a rational check on the numerical constant, the first two terms for b=2 are less than .147883 and .029161; for b=3 they are less than .053891 and .005622 (compare bounding cubes). For j≥3, the mean value bound gives W(4b^(3j))/4 < (23/50)b^(-2j), since [(3/2)/(4−16/512)²]^(1/3)<23/50. The combined tail is less than (23/50)(1/48+1/648)<.010294. Their sum is below .247.

## Turn one selector into actual distinct summands

Now fix a=3^s and the earlier height window [16a³,16a³+floor(a^(5/2))]. Keep the singleton in a compact subinterval αa≤r≤βa with 0<α<β<18^(1/3). On each target class modulo 4a that has such a selector, choose one such r and hold it fixed. The resulting Q=(N−6O(a)−O(r))/(4a) ranges across a consecutive interval of length asymptotic to H/(4a), and lies safely in 0<Q<(3−ε)(a−1)² for some ε>0 depending on α,β. Legendre's admissibility density in each such interval is 5/6+o(1) uniformly: the forbidden forms 4^t(8u+7) have total density 1/6, and rounding errors are O(log a) in these intervals. Excluding the finitely many small cores after removal of powers of four excludes only O_{α,β}(log a) additional Q. The [Hadamard square-box theorem](https://github.com/eliottcassidy2000/math/blob/26a8f8e7e6ad3528392022a39c12a8bd450087a5/research/pollock-moore-two-three-direction-square-box-height-law.md) now yields a genuine three-square lift within the physical cap, with nonzero distinct absolute offsets avoiding |r−a|. Thus all seven positive indices are distinct.

Use the exact selector-window distribution for the interior subinterval, then let α→0 and β→18^(1/3). In each of the four phase classes the lower limiting density of actual representations is at least **five sixths of the selector density**; its smallest value exceeds .4267. This is a positive conversion of a marked local test into physical integer witnesses, but it is not pointwise coverage.

The [odd-axis residue obstruction](https://github.com/eliottcassidy2000/math/blob/cdc6061ea3327137debcb4ae8cfdc1f9c9b9b00c/research/pollock-octahedral-odd-axis-shared-holes.md) distinguishes congruence holes from the physical range. The [Pell Moore cycles](https://github.com/eliottcassidy2000/math/blob/main/research/sixty-modular-cutoff-and-odd-moore-pollock-axes.md) suggest synchronizing independent geometric ladders while preserving their actual heights. The [sparse scale-prime obstruction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pollock_log_prime_selector_obstruction_20261204/README.md) rules out a different finite selection policy. Here the union of both pure axes is priced together, pointing to genuinely mixed centers rather than another reindexing of either pure sequence.
