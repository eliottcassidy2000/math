# All fixed lower deficit thresholds for clean erased comparisons

Fix k≥3 and put t=2e−3−k. For sufficiently large e in terms of k, the exact worst clean placement of e erasures in the high-girth bank of the [capacitated matching theorem](https://github.com/eliottcassidy2000/math/blob/5519342cd14d84fbce691029d2e457976820e053/research/dark-circle-clean-clustered-erasure-bmatching.md) costs
```
f(2e)+ceil(((2k−1)e−(k−1))/2),
f(m)=mt+2e−binom(m,2)+m−1.
```
The erased edges are the pendant matching of the corona of an e-vertex star. Thus the [k=2 star threshold](https://github.com/eliottcassidy2000/math/blob/9521bf0227bb4d37e66b59aa9786e08063928ac2/research/dark-circle-clean-erasures-two-deficit-star-threshold.md) persists at each fixed larger deficit. The result is not uniform for k increasing with e.

## Realizing bounded chord deletions

For m=2e−j endpoints, the induced bank graph F is a forest with c components, by girth greater than 2e. At endpoint v write a_v for its erased degree and g_v for its degree in F. Relative to chord capacity t+a_v, its overload is
```
b_v = (k−j+2−g_v−a_v)_+.
```
For j≥k there is no overload. Otherwise put K=k−j≥1 and D=Σ b_v. The exact number of available chords to discard is ceil(D/2) for sufficiently large e, uniformly across these placements. Each chord reduces at most two overloads. For the upper bound the support P={v:b_v>0} has size Ω(e): every leaf is in P, so if leaves number at least m/8 this is immediate. Otherwise at most L vertices have degree ≥3 (the forest identity L=2c+Σ_{deg≥3}(deg−2)); there are no isolated endpoints. At most 2j vertices have a_v≥2 since Σ(a_v−1)=j (in fact at most j). Thus a positive fraction have g_v=2 and a_v=1. They lie in P for K≥2. For K=1 our use below is only an upper bound; the leaf count may be small, and this case is handled separately.

For K≥2 the forbidden graph F[P] has maximum degree at most k, while overloads are at most k. If D is odd, provisionally reduce one positive overload by one. The bounded degree sequence of even sum has a simple realization on P for large e: after discarding zero degrees, for ℓ≤k the right side of the [Erdős–Gallai inequalities](https://web.iitd.ac.in/~atripath/publications/note_Erdos-Gallai.pdf) is at least the number of other positive vertices, and for ℓ≥k+1 its ℓ(ℓ−1) term already wins. Minimize forbidden edges among realizations. For a forbidden realized edge xy, choose an oriented realized edge uv whose first endpoint avoids x,y and both their relevant neighborhoods at x (the realization neighbors and forbidden neighbors), with the analogous avoidance at y for the second endpoint. The number of excluded oriented edges is at most 2(2+2k)k, while there are D or D−1 oriented edges. The switch xy,uv→xu,yv preserves degrees and removes a forbidden edge. This contradiction gives a realization entirely in the allowed chords. For odd D add one unused allowed chord at the provisionally reduced site. When K=1 only leaves have overload, and the leaf complement matching argument from [the leaf threshold proof](https://github.com/eliottcassidy2000/math/blob/3b54b9de21b22ea6d4e194f6fe68681d49782ba7/research/dark-circle-clean-erasures-next-threshold-leaf-matching.md) works except possibly on two adjacent leaves in an isolated pair, when two chords suffice. Thus for K=1 the loss is at most ceil(D/2)+1, enough below.

## Optimizing the erased matching

For j=0 all a_v=1, and D=Σ(k+1−g_v)_+. Let L be the number of leaves and i the number of isolated pair components. Since the erased matching must cover all leaves, L≤e+i. Nonleaves contribute at most k−1 each; when L>2c at least one nonleaf has degree ≥3, and the entire nonleaf discount from the budget (k−1)(2e−L) is ≥ min(k−1,L−2c), by the forest identity and the elementary inequality Σ min(k−1,z_v)≥min(k−1,Σ z_v). Consequently
```
D ≤ (2k−2)e + L − min(k−1,L−2c).
```
If L<2c+k−1 this gives D≤(2k−2)e+2c; the placement cost f(2e)−c+1+ceil(D/2) is then at most f(2e)+(k−1)e+1. Otherwise D≤(2k−1)e+i−(k−1). Now ceil((M+i)/2)−c+1≤ceil(M/2) with M=(2k−1)e−(k−1): for c=1 there are no isolated pairs, for c=2 there is at most one, and for c≥3 use i≤c and ceil(c/2)≤c−1. The corona of the star attains D=M: it has e leaves, e−1 degree-two sites, and one center of degree e, with c=1. Its maximum degree e fits in the bank degree for sufficiently large e, and a greedy tree embedding is induced by girth.

## Why shared endpoints cannot beat the star

The erased subgraph covers all endpoints. If a component has q≥2 erased edges it uses q+1 endpoints and contributes q−1 to j=2e−m. Hence at least e−2j erased components are isolated erased pairs: nontrivial components together use at most 2j edges. An isolated erased pair has either both endpoints leaves of F (then it is an isolated component of F) or at most one leaf. The nontrivial erased components together contain at most 3j vertices. Thus L≤e+i+3j, where i is the number of isolated pair components of F. When 1≤j<k, overloads are at most K on leaves and at most K−1 at other vertices. So
```
D ≤ (K−1)m + e+i+3j.
```
The bound on discarded chords, together with the available edge count, gives cost ≤f(m)−c+1+ceil(D/2)+1 ≤f(2e)+(k−j−1/2)e+O_k(1), using i≤c and f(m)−f(2e)=O_k(1) for bounded j. This loses at least e−O_k(1) to the star. If j≥k all chords fit and f(m)≤f(2e)+O_k(1), from the concave quadratic f. This also loses for large e. These comparisons use no assumption about bank lies because every surviving report in this ledger is clean.
