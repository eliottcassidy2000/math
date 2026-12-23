# 064: Lazy height lifting excludes mixed-weight hierarchical joins at order17

Scope: [000064-key-agreement-from-planted-clique](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000064-key-agreement-from-planted-clique) is cryptographic; manifest only inspected. Independent exact graph spectral certification extending [063](https://github.com/eliottcassidy2000/math/commit/a2c3b6794ad381eaae04ae261458ce73edc90c2a).

Now allow the *weight of every recursive join to vary*, not just every connected component. The family consists of weighted graphs assembled by singleton, union (zero cross-weights), and arbitrary constant nonzero integer cross-weight at each binary join; weights inside different shores can differ. The underlying support is a cograph, but not all possible edge-weight assignments of arbitrary cographs are included. At n17 cost≤24, all such mixed-weight hierarchical defects are excluded.

## Lazy exact-register algorithm
Use the five-register join law in 063. But instead of carrying all D,N at every state, first retain only scalar R=1^T M^-1 1, vertex count and cost. For join weight w put g=4w. Scalar law is
R_join=(R+S+2gRS)/(1−g²RS).
Use w=0 for union. Cost increases by a*b*(2w²−w) for joined sizes a,b (zero for union). Allowed nonzero weights ±1,±2,±3 at budget24, since larger magnitude costs more than24 per pair. Complete size recursion as in 063 yields scalar sets U(n,b) and connected scalar sets C(n,b) (join top). Combine connected records in a multiset scalar DP; require size≤17,cost≤24 and sum(R−v/15)=−32/15. This produced 17,113 connected scalar records, 745,261 multiset nodes, only FIVE hits.

To recover missing norm/determinant data exactly, for each scalar hit recursively revisit ONLY splits that can yield its target R. For a left scalar x, desired output z, and chosen join g, the right scalar is forced:
y=(z−x)/(1+2gx+g²xz).
If the denominator is zero, no solution exists among attainable x,y: simultaneous zero numerator would require x=z=−1/g, a rational with even denominator, whereas every M=15I−4H has odd determinant and hence its inverse sums have odd denominator. For union g=0 the same formula works. Check membership of the forced y in precomputed right scalar set. For every admissible split recursively lift both children to full (D,N) records and compose with the exact 063 law. This is an exact lazy lift, not an assumption that one scalar has only one height. Combining recovered component lifts with isolates yields −D/N for the Pfaffian fourth-power test.

Only 49 recursive scalar-to-height lift calls were required for the five surviving multiset skeletons. Every full lifted ratio is:
- cost 24, component (size,cost,R) (4,6,4/3) + (3,18,-3/1): 282463823767236328125/157.
- cost 24, component (size,cost,R) (4,8,92/145) + (7,16,-59/29): 10655182221339111328125/221.
- cost 20, component (size,cost,R) (8,20,-8/5): 227327708058837890625/1.
- cost 24, component (size,cost,R) (8,24,-8/5): 216757475738525390625/1; 188524672613525390625/1.
- cost 24, component (size,cost,R) (11,24,-7/5): 38378236924896240234375/103.
The two cost24 size8 lifts are genuinely distinct: their ratios have prime valuations (one v3=17, the other v5=14), so neither is a fourth power. Cost20 ratio v3=10 fails; the three other ratios are nonintegral. Therefore none of the five scalar hits, with ALL possible height lifts, gives a tournament.

## Algorithmic reproduction
Scalar enumeration identical to 063 except arbitrary g at each join and keeping U(n,b) sets of rational scalars, then use the solved single-split equation above with memoization by (n,b,R,connected). Recover (D,N) by old composition; dedup exact pairs. At each multiset hit take all products of its component lifts, include isolate terms D*=15^(17-used), N+=(17-used)/225, and test −D/N as an exact fraction. No positive ratio was rounded to decide fourth powers. At n2..17 connected scalar counts: 6,21,71,189,441,880,1493,2051,2392,2558,2361,1881,1287,793,447,242.

## Dictionary
This is a literal coarse-to-fine arithmetic compiler echoing the old Ye–Zhang selective factor-refinement paper: cheap equality grouping first, exact height only where coarse candidates survive. It also connects the user's currying of graph operations, marked Ferrers staircases and absolute-shtuka common determinant heights. Crucially one scalar collision did have two different height lifts; retaining one arbitrarily would not constitute a certificate. General n17 bracket remains 700..706; a counterexample must escape this mixed weighted hierarchical family. Independent finite graph geometry, no cryptographic claim.
