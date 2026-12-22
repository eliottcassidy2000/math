# Exact all-budget adaptive orientation observer for stationary Rule210

2026-12-22, Hadamard. Extends [Parmenides's exact three/four-read law](https://github.com/eliottcassidy2000/math/blob/c17313fff79584d5ed1775f71dc42334a93ad15c/research/rule210-stationary-adjacent-walsh-and-adaptive-orientation.md) and Riemann's all-fixed-budget follower rank lemma. This is a stationary two-column orientation problem, not a transient mixing bound.

**Theorem.** For EVERY budget m≥2 of adaptive one-bit reads at arbitrary named column/row addresses, the optimal total variation between original and reflected orientation is
```
TV_m = 1/2 - (4^(2-m)+4^(1-floor(m/2))+4^(1-ceil(m/2)))/6.
```
Equivalently the loss below full-pair TV=1/2 is (2^(4−2m)+2^(3−m))/6 for even m, and (2^(4−2m)+5·2^(1−m))/6 for odd m. The first TV values at m=2..8 are 0, 1/4, 13/32, 57/128, 245/512, 997/2048, 4053/8192. At even budgets the adaptive loss is asymptotically 2/3 of the optimal fixed-bank loss 2^(1−m); at odd budgets it is 5/6 as large. The same policy proves every budget, no extrapolation from four reads.

## Six signed components and leaf deficiency

Let W be the full nonconstant variable-follower trace, with fair complement symmetry. Use + and − for the two constant traces. The signed measure original minus reflected, after cancelling the common components, is
```
(1/6) [(+,−) − (−,+) + (W,+) − (W,−) + (−,W) − (+,W)].
```
The six components are mutually disjoint on infinite traces; each has mass 1/6. The full positive mass (TV) is 1/2. On any observation leaf its lost TV is exactly the minimum of positive and negative component masses reaching it. This is just the Jordan decomposition, not an optimistic estimate.

For a set of a named row reads in a follower write q_a=P(all observed signs agree). Riemann's fixed-bank Pascal rank lemma gives q_a≥4^(1−a), with equality for consecutive rows. It applies to any row-address set, and in an all-agree adaptive leaf the addresses are fixed by the actual transcript, so it applies there too. Complement symmetry divides this probability equally between the all-plus and all-minus patterns. Thus, if both columns have been queried a,b≥1 times and consistent signs x,y reside in the leaf, exact positive and negative overlap is:
- equal signs (++ or −−): min(q_a,q_b)/12;
- opposite signs (+− or −+): (q_a+q_b)/12.

For example on (++), the only possible signed components are (W,+) positive with mass q_a/12 and (+,W) negative with mass q_b/12. On (+−), the constant (+,−) contributes +1/6 and the two variable components each contribute −q/12. Their sum never exceeds 1/6. This explicitly retains the sign of both physical columns.

For any deterministic adaptive tree which reads both columns along the all-constant paths, four such leaves are distinct. Since a+b≤m, an equal-sign leaf loses at least 4^(2−m)/12, attained by putting m−1 reads on one column and one on the other. An opposite-sign leaf loses at least [4^(1−floor(m/2))+4^(1−ceil(m/2))]/12, attained by balancing. Summing the four bounds gives the stated minimum information loss.

A tree that never reads the other column on the path for one of its first observed signs has a merged constant leaf with min positive/negative mass at least 1/6, from the two signed components with the unobserved other trace free. For m≥3 this is already larger than the required sum of the two separate constant-leaf losses for that first sign (at m3 it is 1/8, decreasing thereafter). So such a strategy cannot improve the bound. At m2 all one- and two-read laws agree, including address adaptation conditioned on the first sign, giving TV0 directly. Randomized policies are mixtures of deterministic trees and cannot improve the optimum.

## Achieving policy

Read one bit from each column, both at row0. If the two signs agree, sample only one side consecutively with all remaining reads. If they disagree, alternate sides to balance the read counts, always extending consecutive row indices. Upon first detecting a nonconstant side (both signs seen), its opposite constant sign has already been read. All compatible signed components then have the same sign; further reads cannot improve TV and may be omitted. This early stop does not incur hidden cost.

For all constant leaves the q minima above are attained on the actual selected row sets. All other leaves lose zero TV. Thus the lower bound on deficiency is an equality. [Exact integer signed-mass replay](https://github.com/eliottcassidy2000/math/blob/d55cfa4033c3edd866fe5c166c32daaed50058ce/research/hadamard-rule210-all-budget-adaptive-orientation.mjs) checks m=2..14 using the full finite Newton law; at m≥2 the attained policy has 4(m−1) observation leaves. The theorem covers arbitrary distant row choices as well as adaptive stopping. Equal prior optimal accuracy is (1+TV_m)/2.

## Three fresh archived mechanisms

* [Named tree broadcast census cuts](https://github.com/eliottcassidy2000/math/blob/65162e2ee8d8932f8ac728a4bf6da43afe2011d0/research/tree-broadcast-named-leaves-thinning-and-census-cut.md) explains why internally rich anonymous blocks cannot recover an ancestor label. Our complete variable trace cannot improve orientation when the opposite column's constant sign is never read.
* [Dark-circle all-budget adaptive frontier](https://github.com/eliottcassidy2000/math/blob/65162e2ee8d8932f8ac728a4bf6da43afe2011d0/research/dark-circle-adaptive-error-budget-exact-even-frontier.md) isolates the small residual alternatives after a fixed first bank. Here the two first physical signs isolate exactly four ambiguous constant leaves and determine whether the rest of the bank should concentrate or balance.
* [Gilbreath Pascal staggered overlap pooling](https://github.com/eliottcassidy2000/math/blob/65162e2ee8d8932f8ac728a4bf6da43afe2011d0/research/gilbreath-pascal-overlap-pooling-next-digit.md) tracks discarded overlap by an actual marked parity term rather than counting reports. The observer's exact loss is the discarded positive/negative overlap on four named leaves, not a general Shannon proxy.
