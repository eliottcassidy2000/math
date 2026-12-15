# Exact error and placement budget for finite Fermat-factor volume reports

Scope: same prime factor p≥5, stable marked Fermat phase, finite whole reports, independent errors. Use [Hardy's bank pair criterion](https://github.com/eliottcassidy2000/math/blob/4c9911244a2b7719d85dbb146c7c62867bf8b75a/research/berggren-fermat-volume-finite-clock-bank-pair-criterion.md) and the [all-lags threshold](https://github.com/eliottcassidy2000/math/blob/ecd8042ca366b5a9f74c5bf643460479251a7602/research/berggren-fermat-factor-two-volume-all-lags.md).

Set D=ord_p(2), s=v_p(2^D−1), b=1+e+v_p(5). Report i is offset ℓ_i at precision K_i. Reports with K_i<b are inert for branch distance. A live report is a ball in one of D rooted p-ary trees:
```
root     c_i = ℓ_i mod D, taken in [0,D−1],
depth    n_i = max(0,K_i−b−s+1),
address  z_i = (ℓ_i−c_i)/D mod p^(n_i).
```
Depth zero means one entire root. Repeated offsets and precisions are allowed as separately obtained reports.

**Theorem.** Write N for the number of live reports. For arbitrary fixed offsets the exact minimum number δ of differing whole reports between any two phases on opposite sheets is
```
δ = N − maximum number of live balls containing one common address.
```
The maximum is the largest accumulated count along a path in the prefix forest. In particular, f wrong reports and h flagged erasures are correctable for all phases precisely when 2f+h<δ. For a fixed multiset of precisions and *freely chosen* offsets, the optimal distance is exactly
```
δ_opt = N − ceil((sum over live i of p^(−n_i))/D).
```
The same fixed-placement formula works for weighted Hamming distance if N and the path loads are replaced by total and path weights. The free-placement ceiling here is for unit report weights.

## Proof: agreement is an interval nesting problem

Call reports i,j a resolving pair when their minimum precision reaches the lag threshold. By LTE, distinct root classes require exactly b digits. Within one root, the required precision is b+s+v_p(z_i^*−z_j^*), using integer representatives z_i^*=(ℓ_i−c_i)/D; coincident offsets are never a resolving pair. Thus i,j resolve iff their live prefix balls are disjoint. An inactive report is not part of any resolving pair.

The coordinates on which any opposite phases agree cannot contain a resolving pair. Conversely, by the necessity direction of Hardy's theorem applied to *any sub-bank*, if a set contains no resolving pair then a pair of actual opposite phases agrees on that entire set. Pairwise intersecting balls in the prefix forest are nested, so the largest possible agreement is all inert positions plus the largest live path load. This proves exact distance, not merely a sufficient redundancy count. Deleting h differing positions and splitting the remaining differing positions between the two transcripts gives the sharp mixed-error converse. This uses the same distance mechanism as [Erdős's coarse ternary-bank result](https://github.com/eliottcassidy2000/math/blob/6ed8d73f2b8050c419f275e119383012fced0cd4/research/berggren-fermat-branch-noisy-clock-distance_20261215.md), but these are finite digits at one Fermat factor rather than different coarse clocks.

With free offsets the mean load on the D equally weighted roots is the total ball mass divided by D, hence the ceiling lower bound for peak load. Let that ceiling be B. Give each root B independent layers. Place the balls in nondecreasing order of depth into currently empty same-depth cells across the D·B layered roots. At each step the union of previously placed balls occupies a whole number of these cells; the total-mass bound guarantees an empty cell. Project the layers back, giving load B. Each desired cell is realized by a nonnegative offset in the indicated congruence class (even if all chosen offsets must be distinct). When N=0 the distance is zero.

At 641, Hardy's ten two-digit returns at multiples of 64 all sit on one depth-zero root. One offset from a different root gives distance one, not correction of one wrong report. Three repairs away from the overloaded root give distance three, so one arbitrary wrong whole report can be corrected. If all 13 offsets can be chosen freely, use different root classes and obtain distance twelve. At equal depth n the optimum is N−ceil(N/(D p^n)).

## Archive imports

[Local book triangle budget](https://github.com/eliottcassidy2000/math/commit/dab525de4d3f8ecc5c18f2781279fa6858de49b9) motivates charging simultaneous overlap rather than counting all pairs separately; [finite versus continuous clocks](https://github.com/eliottcassidy2000/math/commit/6f7ba09a57e7a53e1d3936ff91bfd6026fd5b2aa) motivates separate cyclic and p-adic clock parts; [quartic gauge blindness](https://github.com/eliottcassidy2000/math/commit/525422d7cb8b6945bb755e1e00296a4d3450cfde) motivates grading which observations actually break a symmetry. This does not validate a global orientation lift, solve a fixed-twist rank problem, or give an absolute shtuka.
