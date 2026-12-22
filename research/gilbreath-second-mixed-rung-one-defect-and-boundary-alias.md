# Second mixed rung: one defect, and an exact boundary alias

Go one step beyond [Euler's first-mixed-cut rigidity](https://github.com/eliottcassidy2000/math/blob/eda3c37a26aa2be87eb3fdcfec84e815b8d8a8d0/research/euler-gilbreath-first-mixed-cut-rigidity.md). At the next deficit one can still correct the [isolating-cut renewal count](https://github.com/eliottcassidy2000/math/blob/f7d38b37a620e0b9abcd354f2ef454dc18f71041/research/gilbreath-two-ended-gap-renewal-and-global-exact-bank-count.md) by a finite cut-local count, but uniqueness really fails at an adjacent size. Here T=u+1≥6 is even, δ=2u−2, M neutral sites, d=M+u+1−δ≥2u, and b=d−2u.

## Only three neutral splits (four when T=6)

A failing mixed cut has exactly l=3 ordinary transitions away from ground, and k=u−3 on the ground side. Indeed for l≥5 and u≥7 the old surplus (u−l+1)(l−1)≥2u−2 over the admitted odd l (check the concave quadratic at 5 and u−2). At T=6 there is no other mixed split. Write the neutral shore sizes as δ+x and δ+y, ground side first. The exact cut minimum from Euler, less d−2, is
```
(3 x_+−x)+(k y_+−y)+(b−2(δ+x))_+.
```
For failure this integer is at most one. Its nonnegative terms force (x,y)=(0,0),(-1,0),(0,-1), or (0,+1) if k=2. The last ground term is zero in all allowed cases. Thus only M=2δ,2δ−1 occur, plus M=2δ+1 at T=6.

## Center size M=2δ: a closed per-cut price

The transition block pays d−2. Failure means at most one purchased crossing outside that block. With no crossing every ordinary row takes exactly its own shore. One ordinary crossing is a swap of an own-shore contact for an opposite-shore contact, with exactly δ² choices in each ordinary row. One ground crossing selects its single lift from the 2δ opposite-side lifts. Thus the exact per-cut count before filtering isolating failures is
```
(1+u δ²) binom(2δ,b) + 2δ binom(2δ,b−1).
```
For u≥7 every such bank passes isolating cuts: even after a swap each neutral has at least two ordinary contacts, sufficient to make every singleton increment nonnegative. At u=5 only a swap in the two-row ground side can cause a failure. The neutral z losing a contact then has exactly one ordinary contact, to the other row v. An isolating failure requires z to lie in one of v's two neutral prefixes that stays within the ground side, and no ground contact in that prefix (including z). All earlier sites in that same-side prefix contribute their ground count, and the only negative increment can be −1 at z; a preceding opposite-side site contributes at least three and precludes failure. Therefore subtract δ times the sum of binom(2(δ−j),b) over the two ordinary ground-side rows v and lengths j of their same-side adjacent prefixes.

The failing cut is unique at center size. Group the ordinary rows by contact-set Hamming distance ≤2: inside each shore distances are at most two, and across they are at least 2δ−2. At least one class has equal row sets and is unswapped, identifying its exact shore. If one class varies it is the swapped class; if neither varies there is no ordinary swap. The larger of the two classes is the ground side when k>3. When k=2 the smaller class is the ground side. Thus these per-cut prices sum without overlap.

## Smaller size M=2δ−1: the boundary site can move

Failure now requires zero crossing contacts. The smaller neutral shore of size δ−1 is fully bought by its rows. On the larger neutral shore of size δ each row omits exactly one site. All b ground contacts are confined to the ground shore. This gives at most δ^l or δ^k possible named ordinary choices per cut, multiplied by the ground binomial; the same per-transition prefix tests give an exact filter for retaining only banks that pass isolating cuts. This is explicit finite enumeration, not a claim all those banks pass.

The row classes are again recovered by Hamming distance ≤2 (across the classes the sets are disjoint). Usually each shore then is forced. Ambiguity occurs precisely if all rows in the larger shore omit the *same* neutral z and no ground lift at z is bought, so z touches neither side. If both placements describe cyclic intervals, this is one bank with two failing cuts, not two banks. More explicitly, the union of contact sets for each class reveals its shore unless there is exactly one invisible neutral. In the latter case only its two assignments are possible; any purchased ground lift at it enforces one assignment. Thus the cut-local enumeration never counts a bank more than twice.

For the exact correction, sum the filtered counts per cut, then subtract binom(2(δ−1),b) per unordered pair of eligible cuts that differ by moving one boundary neutral and interchange the two possible smaller-shore labels at fixed transition split. For each such pair, the row choices are forced and the ground contacts must be on the common δ−1 sites. These doubly counted banks all pass isolating cuts: the boundary site has no contacts and all other sites have at least two ordinary contacts. No triple correction is needed. For example T=6 gives M=15, δ=8, d=13, b=3. Arrange (g,A,X,z,B,Y) with |A|=2, |B|=3 and |X|=|Y|=7. Both cyclic cuts pass through the gap containing z. Rows in A buy X, rows in B buy Y, and any three ground lifts on X produce the same two witnesses of distance twelve.

## The extra larger size at T=6

When k=2 and (x,y)=(0,+1), the ground shore has δ neutrals and the opposite shore δ+1. The two ground-side ordinary rows each buy the entire own shore and one additional contact on the opposite shore. The other three ordinary rows buy their entire own shore. Ground buys only own-shore contacts. Thus the exact per-cut price is (δ+1)² binom(2δ,b), with isolating cuts automatic since each site has at least two ordinary contacts. Hamming row classes still identify the shores, since the three opposite rows agree and give their entire shore. No overlap correction is needed.

Taken together these formulas give the exact mixed-failure subtraction from the renewal count at δ=2u−2: apply the appropriate size rule, or no subtraction if none applies. The statement concerns the latent interval bank, not actual primes.

Archives used as operations: [proper-face Kummer comparisons](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) suggest keeping the invisible boundary direction rather than assuming local agreement identifies it; the [sharp 144-point integral-permutation alias](https://github.com/eliottcassidy2000/math/commit/4ebc3fda818ebfdfdf8fbcc23b2f7eb3773a9878) suggests asking which common mark would distinguish two globally different lifts; the [exterior-trace budget](https://github.com/eliottcassidy2000/math/commit/d29d2ad7f83a550906e587a2f16651c78b4ff212) suggests reducing the first failing range to extremal shore budgets before counting named realizations.
