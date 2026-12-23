# Cyclic 41/223 — 000006: even tournament projections and the rigid 7–8–9 corridor
Source: [pinned FAEST opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000006-faest/README.md); threshold scope only. Independent continuation of the binary-matrix/tournament program (two named new vertices as a small threshold), not a signing or fault-analysis method.

## Even n theorem
For even n=2s>=2, a tournament adjacency A over F2 satisfies A²=A iff it belongs to a family possible precisely at n divisible by 8. The exact count for n divisible by 8 is
    I_even(n)=4 * 2^{s(s-1)/2} * product_{i=1}^{s-2}(2^i+1).
Every one has rank s.

Proof: Let l(x)=sum x_i and B(x,y)=x·y+l(x)l(y), the nondegenerate alternating polar form of q(x)=binom(wt(x),2). From A^T=J+I+A and J²=0, idempotence of both transposes implies JA+AJ=J. Thus all row sums have common parity t, all columns 1+t. In particular 1 is in K=ker A for t=0 and U=im A for t=1. On K, q=0; on U, q=l. Both are Lagrangian for B (since q restricts linearly, and dimensions sum to 2s). As q(1)=s mod2 and l(1)=0, s is even. Also K is maximal totally singular, requiring split q, which by the prior octal law means n=0,2 mod8. Intersection is n=0 mod8.
Conversely, choose:
- t=0: a maximal singular K containing 1; choose Lagrangian complement U with q|U=l;
- t=1: a maximal singular U containing 1; choose singular complement K.
Projection onto U along K represents q, because q(k+u)=l(u)+B(k,u)=l(u)+k·u (l vanishes on whichever contains 1). Thus it is a tournament. For t=0, take any initial singular complement and write all Lagrangian complements as graphs of symmetric matrices; q on the graph is their diagonal functional, which l prescribes, while off-diagonal coefficients are arbitrary. For t=1 the same description has zero diagonal. Each shore choice has 2^{s(s-1)/2} complements. Singular max subspaces containing 1 correspond to maximal singular subspaces of 1^perp_B/<1>, a split form of dimension 2(s-1), hence 2 product_{i=1}^{s-2}(2^i+1). The two t values double this.

## Rigid corridor
Previous [odd-order theorem](https://github.com/eliottcassidy2000/math/commit/91027f1a56b1f52d5e3b8dd6987f1778bf968db7) gives I(7)=240, I(9)=17280. The even formula gives I(8)=3840. All idempotent 7-tournaments have neither source nor sink, since removing one would leave an impossible idempotent 6-tournament. Attach a source OR sink to any of them: the extended matrix squares to itself because old row and column sums are odd. This gives 2*8*240=3840 distinct labeled 8-tournaments, exhausting I(8)! Every one has exactly one extreme vertex. Attach the opposite extreme to get I(9)=9*8*240=17280, so every idempotent 9-tournament is a unique idempotent 7-core between a source and a sink. As every minimum-rank 9-tournament is idempotent, the whole minimum-rank population has this structure.

More generally for even n=0 mod8, the proportion of its idempotents having an extreme vertex is n/2^{s-1}; no two opposite extremes are possible because n-2=6 mod8. For odd n=1 mod8, n>=9, the proportion with both extremes is n(n-1)/(2^{s-1}(2^{s-1}+1)). This is exactly 1 at9, then shrinks; at17 it is 272/16512. These counts follow by adding/removing extremes and the product counts. Thus the 7–8–9 corridor is not a universal eventual recursion.

## Replay
All 32,834 even labeled tournaments of orders 2,4,6 reject idempotence. All 2,097,152 order-7 tournaments yield 240 idempotents. Explicit extensions generate 3,840 different order-8 and 17,280 different order-9 matrices, each square checked. Exhaustiveness at8,9 is the counting theorem, not a scan of every tournament.

## Three bridges
- [Root split source-sink census](https://github.com/eliottcassidy2000/math/blob/443b698c15c440fcfa06932c30a57e6c12fc263c/04-computation/tournament_root_split_source_sink_census_thm4177.cpp): exact source/sink contraction reveals the 7-core.
- [Retained root sewing](https://github.com/eliottcassidy2000/math/blob/443b698c15c440fcfa06932c30a57e6c12fc263c/session197/path-polynomials/verify_retained_sewing_source_scope.py): a physically attached extremal layer changes a rank statistic without changing the core.
- [Chirality/toothpick parity box](https://github.com/eliottcassidy2000/math/blob/443b698c15c440fcfa06932c30a57e6c12fc263c/04-computation/chirality_toothpick_tournament_parity_boxeph_S213.py): transpose swaps the row-parity t=0 and t=1 projection families.
Kaczynski's balanced-core doubling preserves named reversing symmetry; here ordered source/sink completion is exact and rigid at the first octal cutoff only, not at every rung. No Chan–Pak proof claimed.
