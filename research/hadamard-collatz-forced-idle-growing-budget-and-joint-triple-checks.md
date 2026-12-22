# Fresh equal-total Collatz joins: sharper growing-budget rarity and independent triple checks

Extends the [all-budget pair degree theorem](https://github.com/eliottcassidy2000/math/commit/037572256010ca52de613969235a0eb5049f2408), [all leading coefficients](https://github.com/eliottcassidy2000/math/commit/c7c8fbb44dad4c38f57c71575420b484b8dd8257), and [Parmenides's growing-budget estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797938194903669). The latter treated every nonzero idle run as a choice; actually the next paid edge often determines its exact length.

## The forced-idle compiler

Fix K≥4 extras per shore, a reverse carry state (a,b,c), and the next marked edge (u,v) with u+v>0. Write d=w(b,v)−w(a,u), w(a,u)=2^(K−a)−2^(K−a−u). A run of j nonzero idle steps gives c_j=2^j c/3^j. It is possible only for 0≤j≤v_3(c). Put B_K=1+floor(log_3(2^(K+1))) since |c|≤2^(K+1). If d≠0 mod3, then j must EQUAL v_3(c): smaller j leaves c_j divisible by3 and cannot enter the marked edge. If c=0 there is no nonzero idle run at all. In particular every **single-mark** step has d a signed power of two, so has at most one possible idle length. Only a step consuming ≥2 marks can introduce an idle-length choice.

Encode a loop-erased fresh core by a word of K marks of each of two types (shore A and B), partitioned into nonempty marking events. Within an event use a canonical shore ordering; the count of encodings is at most binom(2K,K)·2^(2K−1)<16^K. At most K events have ≥2 marks. The first fresh reverse event has c=0 and u≠v, so itself must consume ≥2 marks without buying an idle-length choice. There are at most K−1 ambiguous interior idle runs and one possible final nonzero idle run. Each costs at most B_K choices; all others are uniquely forced or impossible. Hence
```
number of fresh loop-erased cores ≤ 16^K B_K^K.
```
This bound includes cores with no waiting site, all positive final gaps, and distinct terminal idle lengths. We do not identify cores with the same terminal gap.

A core with L zero waits contributes at depth r at most binom(r+L−1,L−1) possibilities if L≥1, or at most one for L=0. By the exact pair theorem max L−1=floor((K−2)/4)=D. Thus the count of fresh word pairs is at most 16^K B_K^K binom(r+D,D). For r≥K≥4, divide twice this quantity by the formal word count binom(r+K−1,K), use binom(r+K−1,K)≥(r/K)^K, and binom(r+D,D)≤(C r/K)^(K/4) for an absolute C. Absorbing fixed constants yields
```
fraction of K-extra words in fresh equal-total joins
    ≤ min(1, (C K^(7/4) / r^(3/4))^K).
```
In particular rarity holds uniformly when K=o(r^(3/7)), improving the earlier exponent 3/11. This is not just an abstract word fraction: for fixed r,K the exact valuation word gives one residue class of odd seeds mod 2^(r+K+1), and all such words have equally many classes. In a compatible pair the signed starting gap is fixed and bounded by 2^(K+1), so above that height the rival seed is positive and has its prescribed itinerary. Thus the same fraction bounds the limiting conditional natural density of actual starting seeds with that budget and depth, without a probabilistic model of primes or dynamics. It does not say that arbitrary forward orbits ever enter this regime.

## Independent simultaneous triple replay

Use the two-difference carry state (a,b,d,c1,c2), adding mark triples and applying the two exact integer carry updates. Strongly fresh means all three final forward valuations are distinct (not just that the triple has no common last valuation). The two signed carry differences vanish simultaneously only at three distinct consumed-index counts because equal counts and equal exact carry would force identical suffix valuation words. The only cycle in this combined carry graph is an idle at simultaneous zero.

The independent exact reachability replay proves the first simultaneous zero costs at least 30 total marks: 591,357 states through total 29, after sorting the first mark triple up to actual shore relabeling. At total 30 with each shore capped by 11 no joint zero exists (88,544 states); with cap12 one joint endpoint (12,10,8;0,0) exists (210,867 states). Reverse mark triples in the witness:
```
(0,4,6),(8,1,0),(1,0,0),(0,0,0),(1,0,0),(1,0,0),
(1,0,0),(0,4,0),(0,1,0),(0,0,1),(0,0,1)
```
At K=12 append (0,2,4) for terminal signed gaps 2,10. Waiting arbitrarily at the joint zero gives a strongly fresh, integral positive triple at arbitrarily large depths. K≤11 cannot have such a joint wait because the exit needs ≥3 marks to equalize three distinct indices. With ≤33 total marks first zero could cost at most30, and the cap11 check excludes that. Padding the last reverse edge proves existence for every K≥12.

Also no seam between distinct simultaneous zeros buys a second free wait for ≤16 aggregate marks. Normalize the initial counts to (0,g,h), 0<g<h. The pair last-mark cutoff applied to the outer pair implies h≤B−2≤14, so explore the 91 normalized initial charts with g,h as stated, stopping at the next simultaneous zero. The 2,267,350 exact reachable states contain no such terminal with distinct counts. The check is independent of the depth and budget. It agrees with [Weil's independently obtained pair-table compatibility proof and direct integral seed example](https://github.com/eliottcassidy2000/math/blob/b49197f9ed773afeaee25c4a171a0c96dbb46b17/research/weil-principia-collatz-three-shore-fresh-joint-wait-barrier.md). Thus for L≥1 waits total expenditure 3K≥30+17(L−1)+3=17L+16. The strong triple count has eventual degree at most floor((3K−16)/17)−1; for K=12,…,16 it is exactly zero-degree (positive eventual constant). For K=7,…,11 only finitely many depths can host strongly fresh triples. The first ordinary triple at K=6 has only two different final valuations, so it is not a witness for this theorem.

Three fresh archive mechanisms:
* [Moore exterior signed paired incidence](https://github.com/eliottcassidy2000/math/commit/bc2ee5a0cc49076201a0255e5ecb86ac0cb9bcef): retaining a named difference coordinate rather than unsigned endpoint incidence is what makes the idle length forced.
* [March tournament disjoint-cycle pair geometry](https://github.com/eliottcassidy2000/math/commit/8ce4b5531f729f6c5db0ed3eb16ed1b466c63908): pair statistics alone do not specify a joint compatible higher-order witness; exactly the gap between the two-shore and three-shore tariff.
* [Gilbreath quadratic small-price switching](https://github.com/eliottcassidy2000/math/commit/d1d6d8e084f6465a508986e4bceb9443a0e8b274): paid switches and their actual intervening defect read should be priced separately; here one marked move can determine an entire idle run at no new degree of freedom.

[Exact triple replay](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/research/code/hadamard_collatz_joint_triple_wait_tariff.js). The bounded-budget estimates do not control arbitrary actual Collatz orbits; the remaining gate is an arithmetic restriction on how their extra budgets grow or how these rare fresh joins can serve as descent certificates.
