# Global forbidden-color palette law, all widths and all m≥4

Completes [Euler's connected full-palette law](https://github.com/eliottcassidy2000/math/blob/48389544262b11fcda4767d650c631f889a9c5ee/research/euler-gilbreath-crown-connected-full-palette-law.md) and the [global two-color runner-up](https://github.com/eliottcassidy2000/math/blob/17a5cef69920bd214cf932b7fc2cb94c80a2b2f2/research/gilbreath-crown-global-mixed-color-runner-up-all-width.md). The missing stronger tree budget is a *color incidence* inequality. For m≥4 and 2≤q≤m, the exact unrestricted zero-rectangle capacity using q forbidden colors is
```
T(floor((K−q)/2)) F(ceil((K−q)/2)),
T(w)=binomial(w+m−1,m−1), F(w)=T(w)−w−1,
```
when K≥q+1; positive rank product is impossible for K≤q. Requiring at least q colors gives the same maximum because capacity decreases with palette size. Euler's connected corner plus q−1 pure guards is an attaining integral construction. In particular K=8,m=4,q=2,3,4 gives 320,160,70 respectively.

## 1. New color incidence lemma

For a complete bipartite edge-colored graph with r,s≥2, no properly colored cycle, and no twin color-signature rows or columns, let N=r+s, q be the number of colors and p_v the number of colors incident to vertex v. Then
```
Σ p_v ≥ 2N+q−4.
```
If r=2 (or s=2), write k for the number of columns with both colors equal. Such columns use distinct shared colors because columns cannot be twins. The sum of the two row palette sizes is q plus the number of shared colors, at least q+k. Column palette sizes sum to 2s−k; the asserted bound follows.

For both r,s≥3, use [Yeo's monochromatic-vertex consequence](https://www.sciencedirect.com/science/article/pii/S0095895697917287) as in the proper spanning tree proof. Remove a monochromatic vertex v of color c; it does not destroy distinct signatures, and both remaining side sizes are ≥2. Let δ=1 if c vanishes entirely, otherwise zero. The palette incidence loss is one for v plus t for the opposite vertices that no longer see c.

The c-neighborhoods of vertices on the shore of v are nested: incomparable c-neighborhoods would make a properly colored four-cycle (both diagonal edges of color c, both off-diagonal edges different from c). The largest remaining c-neighborhood is proper, since v is the only full one by distinct signatures. Thus t≥1. If c disappears, t is the entire opposite shore, at least2. In either case the loss is at least 2+δ, proving the incidence inequality by induction.

## 2. A stronger global width budget, with palette cost

Use the graph of closed zero components and its properly colored spanning tree from [the all-color theorem](https://github.com/eliottcassidy2000/math/blob/8a67fffd9381b444e0931ac4c1613a941b0fbced/research/gilbreath-crown-all-colors-zero-frontier-properly-colored-tree.md). Here w_v is component free width. Let d_v be its degree in the proper tree, h_v the sum of lower-corner coordinates whose colors do NOT appear among its tree-incident edges, and e_e the excess of lower-coordinate sum over K+1 on each tree edge. Every incident color represented in the full graph forces its lower-corner coordinate ≥1, because its opposing coordinate is at most K. Therefore
```
h_v ≥ p_v−d_v,
Σ h_v ≥ Σp_v−2(N−1) ≥ q−2.
```
The exact tree charge identity is
```
Σ w_v + Σ h_v + Σ e_e = K−N+1.
```
Consequently
```
Σ w_v ≤ K−q−N+3.
```
This is the palette-priced width budget, stronger than the original N-only bound. Also q≤N−1: the monochromatic elimination order used to construct the spanning tree assigns one color to each nonfinal vertex, and every full-graph edge uses its earlier endpoint's color.

For r,s≥2, concentrate widths on each shore and set a=W_A+r−2, b=W_B+s−2. The product of ordinary sizes, hence of hidden ranks, is at most
```
(T(a)+1)(T(b)+1),  a+b≤K−q−1.
```
Writing S=K−q, the comparison in the global two-color proof applies with virtual width S+2. For S≥3 it is strictly below the connected candidate with free-width sum S:
- after filling any slack and taking a≥b≥1, (T(a)+1)(T(b)+1)<T(a)F(b+1);
- for b=0,m≥5,a≥1 use 2(T(a)+1)<T(a)F(1);
- for b=0,m=4,a≥2 use 2(T(a)+1)<T(a−1)F(2).

## 3. The small palette-slack cases

For S≤0 there is no disconnected pair, since N≥4 forces the width budget negative. If S=1, the budget forces N=4 and all free widths zero; q≤N−1=3. For q=3, the exact charge identity gives Σh+Σe=1, so at least one of the two opposite leaves of the four-vertex path has h=0. That leaf is pure, contributing no hidden rank, and the product is at most 1·2=2≤F(1)=m−2. For q=2 the global two-color proof already gives the same upper bound.

For S=2,m≥5 the comparison with a+b≤1 works: if filled a=1,b=0 then 2(T(1)+1)<T(1)F(1). For S=2,m=4, we have N≤5. N=5 allows only width-zero components, ordinary product at most6. N=4 with zero free widths has product at most4. N=4 with total free width1 permits q≤3. The q=2 case is already proved. For q=3 the charge identity leaves Σh+Σe=1. If the width-one component is an internal vertex, either its shore's leaf is pure (rank≤4, opposite rank≤2), or the other shore's leaf is pure (rank≤5 vs1). If the width-one component is a leaf and h=0 there, its rank is F(1)=2; that shore ranks≤3 and the other≤2. If it has h>0 the other leaf is pure, leaving ≤5 vs1. Every product is ≤8=T(1)F(1). This completes the disconnected upper bound for every palette slack.

For a connected shore Euler's exact construction and rank bound apply: q positive lower coordinates require q−1 guards, leaving w+v=K−q. The strict interlacing ratios in the global two-color theorem show the unique maximizing split w=floor(S/2), v=ceil(S/2). The q−1 pure guards are rank zero, so the construction attains the formula with exactly q colors.

## 4. Finite audit and interpretation

The connected-complement slope graph rank theorem was used to classify every zero closure for m=4,5 and K=3,...,8. For m=4,K=8 the respective palette maxima q=1,2,3,4 are 480,320,160,70; for m=5,K=8 they are 2015,1085,465,180,60. All match the all-width formula (q=1 uses the earlier unrestricted monochromatic theorem).

Each extra forbidden color now incurs an exact one-unit price, rather than just a heuristic loss of dimensions. A repeated edge color changes how the component tree is glued; the invisible unused coordinate inventory is the excess that measures it. This is the same named integral defect principle as the two-lattice and Ferrers guard work, with the K4 pairwise comparison graph and pair-of-pants tree replacing scalar averaging. The conclusion is finite crown compatibility geometry, not prime-tape realization.
