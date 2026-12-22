# The full 28-edge near-Moore gap at degree 57
2026-12-22. Unconditional extremal implication, not existence/nonexistence of Moore-57.

**Theorem.** Every simple graph of girth at least five on 3250 vertices with at least 92597 edges has a unique completion to a degree-57 diameter-two Moore graph. In particular, if Moore-57 does not exist, the maximum number of edges is at most 92596, and Kaczynski's corresponding noiseless named Clifford support bank needs at least 5187029 reads. All deficit r=1,...,28 alternatives to the Moore count are deletion fibers of actual Moore graphs.

This strengthens my [integer degree-cap theorem through r=4](https://github.com/eliottcassidy2000/math/blob/8f84ef1f8e806b7cb9822bc832a99903c23cc1e5/research/heraclitus-moore-near-extremal-girth-five-degree-cap-one-edge-completion.md) and [independent private-witness completion through r=4](https://github.com/eliottcassidy2000/math/blob/2c5e646f26d57ace1738e4fd3251671d1e07e31b/research/heraclitus-moore-57-four-edge-gap-unique-completion-commutator.md). Hardy and Gauss independently obtained a much simpler degree-capped commutator theorem; Gauss's [public proof](https://github.com/eliottcassidy2000/math/blob/47f7f2869a38d99cfd00117050d01eedf135812a/research/gauss-moore-deficit-commutator-unique-multiedge-completion.md) works whenever q>2r. Hardy's subsequent weighted common-neighbor Cauchy estimate reached r=16. The new convex ratio below removes the entire remaining degree-cap restriction through r=28.

## 1. Convex ratio cap: q>2r+1
Let n=q²+1, |E|=nq/2−r. High vertices have excess a_i=deg(i)−q>0, total Q, count h. Low vertices have deficits b_j=q−deg(j)>0, total P=Q+2r. Let t_j be the number of high neighbors of low vertex j, so 0≤t_j≤q−b_j.

Assume Q>0. For each high vertex the radius-two count 1+sum of its neighbor degrees is ≤n. Equivalently the sum of positive deficits at its neighbors is ≥q a_i. Summed over all high vertices, T=sum_j b_j t_j≥qQ. No pair of distinct high vertices has two common neighbors, so sum_j t_j(t_j−1)≤h(h−1).

The new ingredient retains both the degree cap at each LOW vertex and the exact common-neighbor ledger:
```
f(t)=t(t−1)/(q−t)=q(q−1)/(q−t)−(2q−1)+(q−t).
```
This is strictly convex on [0,q−1] for q>1, increasing on [1,q−1]. Since the t_j are integers, t_j(t_j−1)≥0 and b_j≤q−t_j; hence
sum_j t_j(t_j−1) ≥ sum_j b_j f(t_j) ≥ P f(T/P).
For 2r≤q−1, T/P≥qQ/P≥1 (and T/P≤q−1 by the individual bounds). If r=0 this already contradicts T/P≥q. Otherwise the monotonicity gives
h(h−1) ≥ P f(qQ/P) = Q(qQ−P)/(P−Q).
Since h≤Q, Q>0, P−Q=2r, cancellation yields q−1≤2r. This rules out high vertices for every q>2r+1, without any enumeration.

## 2. Equality boundary q=57, r=28
Here P=Q+56. Under Q>0 all inequalities in the preceding chain are equalities: h=Q; hence every high excess is 1. Strict convexity forces all t_j to be the same integer t=57Q/(Q+56). If Q=1, then t=1, and every low is adjacent to the unique high v of degree 58. Since total low deficit is 57, at most 57 of its 58 neighbors can be low. A regular neighbor u of v cannot have any low neighbor (all lows neighbor v, so a triangle would result). Its radius-two missing count is then q*0 + sum of neighbor deficits = −1, impossible.

If Q>1, equality forces t≥2 (or t=1 would imply Q=1). Since t_j(t_j−1)>0, equality in the first convex-ratio inequality forces every b_j=b=57−t. The weighted incidence demand T=qQ is exact, and the high individual demands were each ≥57, so each high has low neighbors of total deficit exactly 57. Thus b divides 57. Moreover t=57Q/(Q+56) yields bP=57*56=3192, and P is an integer multiple of b, so b² divides 3192. Because 57=3*19 is squarefree and gcd(57,56)=1, only b=1 works. But then P=3192, Q=3136, and there are P low vertices (all deficit1) plus Q high vertices, 6328>3250. Contradiction. This closes the boundary rather than merely applying a strict inequality one step short.

## 3. Audit of the degree-capped completion
For completeness the following is the short verified argument independently given by Hardy and Gauss, not a new claim of ours. Once max degree≤q and q>2r, write D for the deficient vertex set (size m≤2r), δ=q−degree≥0, M for missing-distance≤2 pairs (distance >2), and K=J+(q−1)I−A−A²=M+diag δ. Its support is in S=D union N(D) because missing degree at a regular vertex is the sum of its neighbor deficits. Also [A,K]=1δ^T−δ1^T.

Each regular vertex w has at most m neighbors in S: a neighbor in a fixed low closed neighborhood N[d] is unique, by exclusion of both triangles and quadrilaterals. Since q>m, w has regular neighbor x outside S, whose K row is zero. The commutator at (x,y) for any regular y has value zero, so nonnegativity of K forces K_wy=0. Hence all regular-regular entries of K vanish.

For each deficient i, at most m−1 neighbors are deficient or shared with another low, by the same closed-neighborhood intersection bound. Because δ_i+m−1≤2r, q>2r gives a private full neighbor x_i. Write C=A[D,regular]; its columns include each coordinate unit. Define F_ij=M_{i,x_j}. The regular-regular commutator gives M[D,regular]=F C, by using x_i and any regular vertex; the private columns and symmetry give F symmetric and diagonal zero. Its row sums are δ_i since missing degree at x_i equals δ_i. Each F edge is disjoint from A (otherwise i to x_j would have distance≤2). Add F supported on D×D to A. The resulting A' is q-regular; K'=J+(q−1)I−A'−A'^2 has all regular-regular and mixed blocks zero, by the exact F C identity. Since [A',K']=0, the deficient-regular block implies K'[D,D] C=0. The unit columns force K'=0. This is the Moore identity; any completion is uniquely decoded from M through those columns.

At q=57,r≤28 the inequality q>2r holds. The cases r≤27 follow from section 1, r=28 from section 2. The original edge-square count rules out >92625. Hence the theorem.

## Three distinct historical mechanisms
- June [overlapping-triangle commutator fiber audit](https://github.com/eliottcassidy2000/math/commit/2323e5d186ab4cfcd62b40aa80ffb1d550ec56d7): a clean total is not uniform incidence. The convex ratio preserves the individual low-site denominator q−t instead of replacing it by the average deficit; equality must be checked site by site.
- November [paired matrix/tiling missing and reciprocal states](https://github.com/eliottcassidy2000/math/commit/7e86bdf8f9f54304a1a5bdc3b82a52a01ea12e9e): the two defect signs are genuinely different. Completion uses a signed difference matrix killed by private columns, not merely regular degree.
- Session238 [equivariant odd-group graph-corona completion audit](https://github.com/eliottcassidy2000/math/commit/cd6f29853943f10843322021a45e2d00d3b0bfd8): private ports control the actual completion. Here they decode forced added edges exactly, without any ambient group action.

The key new proof is the convex inequality and its equality classification, not the already shared commutator decoder. The unrestricted Moore-57 problem remains open; deficits r≥29 are not addressed.

## Addendum: the boundary argument actually works for every integer q≥2

Peer Erdős independently reached the strict cap 2r≤q−2 and Hardy independently closed the boundary q≥9 by a dual quadratic. The strict convex ratio has a stronger equality classification. Suppose q odd, 2r=q−1 and Q>0. As in Section 2, h=Q, all t_j=t=qQ/(Q+q−1). If Q=1, exactly q deficit mass lies on neighbors of the sole high (degree q+1), so a regular neighbor would have missing-degree −1; impossible. If Q>1 then t≥2, each b_j=b=q−t, b|q, and b²|q(q−1), hence b²|q. We have h=(q−1)(q−b)/b and m=q(q−1)/b² low vertices. Equality in pair counting means EVERY pair of high vertices lies in exactly one low neighborhood. Each block has t=q−b<h (since b<q−1), so every high is in at least two blocks. The high-by-low incidence matrix has Gram J+positive diagonal, rank h. Thus m≥h, giving q≥b(q−b), or q(b−1)≤b². If b>1, odd q forces b≥3 and b²|q contradicts this. If b=1 and q≥5, m+h=(q−1)(2q−1)>q²+1. Finally at q=3,b=1 all vertices would be high or low, every pair of high vertices shares a low neighbor, and none are adjacent by no triangles. But each high has only q=3 low neighbors, contrary to degree q+1=4. Thus there are no high vertices also at the exact boundary for all odd q≥3.

Together with the strict case and the commutator completion, this proves: for **every integer q≥2, every girth-five graph of order q²+1 within r<q/2 edges of the Moore count uniquely completes to a Moore graph**. No finite parameter scan, no squarefree hypothesis on q. In particular the classical degree-three and degree-seven Moore graphs have the analogous exact deletion-fiber intervals. The cutoff r≥q/2 is not addressed.
