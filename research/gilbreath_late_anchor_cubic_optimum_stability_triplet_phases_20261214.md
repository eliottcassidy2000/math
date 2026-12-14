# Stability of the exact late-anchor cubic optimum

The [clipped weight bound](https://github.com/eliottcassidy2000/abstract-structures/blob/4215136c6d086e2ae33f456c2755465621c95a26/cards/marked-ray-escape/gilbreath-late-anchor-weighted-cubic-bracket.md) and [Hadamard's matching complete-mixability construction](https://github.com/eliottcassidy2000/math/blob/9769ec272a53f96701b60414a831608c72db806f/research/gilbreath_late_anchor_exact_cubic_constant_complete_mixability_20261214.md) give the exact saving γ=0.42071718617165… . Equality in their common dual also forces the shape of **every** asymptotically optimal bank, not just the constructed bank.

Use the same all-factor pre-corridor model: partition m eligible primes into product anchors strictly below P; x=P^(1/3), h=π(x). Let a>0 satisfy (1−a)e^(3a)=1+2a, t=e^a=2.046999918…, and s=e^(−2a)=0.238651599…. The normalized zones are low (0,s), middle (s,t), high (t,∞), in the variable v=p/x. In a bank of size m/2−(γ+o(1))h, apart from o(h) rows, every bin is one of:

1. two high primes;
2. one low and two high primes, with (s+o(1))h such bins;
3. three middle primes, with ((t−s)/3+o(1))h such bins.

Furthermore almost every middle triple has actual product (1−o(1))P, in the sense that for each fixed ε>0 only o(h) have product below e^(−ε)P. Result is up to negligible differences in the boundary convention for s,t. Banks may be assumed to be partitions: assign every eligible prime to one covering anchor, then delete redundant factors. This does not increase the number or the cap; the stability claim is for that essential-factor partition, not for gratuitous unused factors in non-squarefree anchors.

## Dual slack is a stability certificate

Use the row-budget-one weights
```
w(v) = 1/3 + clip(log v, −2a, a)/(6a).
```
For large P no feasible row has four positive weights, because each positive item has v>s and (s x)^4>P. If there are three positive items, their log sum is ≤0 since the product of their primes is <P and the other factors (if any) only decrease the remaining budget. Clipping their upper tails decreases the sum; their lower tails are not clipped. Otherwise there are at most two positive weights and each is ≤1/2. Thus every row slack d=1−Σw is nonnegative, without first discarding the long rows. Summing over the partition,
```
Σ d = B − Σ_p w(p/x) = B − (m/2−γh+o(h)).
```
For a near-optimum this is o(h). A row of size ≥4 contains some p≤P^(1/4); disjointness bounds the total number of factors in all such rows by O(P^(1/4) log P)=o(h). They may be set aside.

Fix a small η>0. Remove rows meeting a log-distance η of −2a,a, or 0. These collars contain O(η h)+o(h) eligible primes by the prime number theorem. A removed row has at most three factors after the earlier exclusion, so this bounds both bad row and bad factor counts. Remove also rows with d≥η/(6a); their number is at most (6a/η)Σd and they have at most three factors. On a remaining row:

* A singleton or an empty row has slack ≥1/2. A pair must have both items high, since any low or retained middle has weight at most 1/2−η/(6a).
* If a triple has a low item (zero weight), it must have two highs for the same reason.
* If a triple has no low but has a high, high clipping loses at least η/(6a) from the unbounded affine weights whose sum before clipping is ≤1. So the triple cannot remain.
* A middle triple has d = −log(product/P)/(6a). Thus its product is greater than e^(−η)P.

For fixed η the exceptions total O(η h)+o(h); then let η decrease to zero. More quantitatively if the excess over the dual is Δh+o(h), the bad fraction is O(η+Δ/η)+o(1) for fixed η. Thus O(sqrt(Δ)) errors at a collar/log tolerance of order sqrt(Δ), with P→∞ taken first. All low and middle mass outside the exceptions must be consumed in the displayed bins, and the prime count on a fixed normalized interval is its length times (1+o(1))h. This proves the forced row counts. It also shows that any subsequential limiting joint law of the logs of a uniformly chosen middle triple (randomly order its members) is an exchangeable complete mix with one-coordinate density e^u/(t−s) and sum zero. Construction gives one such mix; near optimality of an arbitrary sequence forces the same constraints, not the same coupling.

## The cubic threshold forces two genuinely different middle triples

Among middle triples no row can have all three p>x, and all three p<x outside the collar around x cannot nearly saturate the product. Hence up to o(h), every middle triple has one or two factors above x; their counts are forced by the supply (t−1)h above x and (1−s)h below x:
```
 middle triples with exactly one prime >x: ( (3−t−2s)/3 + o(1))h
                                           = (0.1585656276567… +o(1))h;
 middle triples with exactly two primes >x: ( (2t+s−3)/3 + o(1))h
                                           = (0.4442171451872… +o(1))h.
```
In particular any strategy that bars triples with one above and two below x cannot attain the exact second-order constant. This pins down a structural reason the [older mixed-plus-small-only construction](https://github.com/eliottcassidy2000/abstract-structures/blob/c8270ca43344fe11a58e546726d9f5174f2159da/cards/marked-ray-escape/gilbreath-pre-corridor-anchor-cubic-leftover-savings.md) could not be optimal. It is not a restriction on the universal distinct-incidence model, and it does not identify the hot marks of the live fold.
