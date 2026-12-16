# The possible 397-set leaves either no excess contacts or one small core

**Conditional on the existence of a degree-57 Moore graph and an independent 397-set in an edge grid.** The checkpoint [399-extension and edge-grid bound](https://github.com/eliottcassidy2000/abstract-structures/blob/9162f22e64e23bb130a66568c7f8a3c1c309b3c3/abstract-concepts/moore57-399-coclique-extension-and-edge-grid-397.md) forces the missed vertices of such a set to be exactly the two adjacent endpoints u,v. In this case all vertices with more than eight contacts to the set have exactly nine, lie in the grid rather than at a head, and induce either the empty graph or one connected girth-five-or-higher graph on 19–31 vertices. This narrows the 397 completion problem; it does not rule out 397 or decide Moore existence.

## The weighted radius-two test

Use the previous notation: outside the independent set write x=8−(number of contacts), and let B be the induced adjacency there. Then

    sum x=195,  sum x(x−1)=174,  Bx=3+7x.

The missed endpoints have x=8 and use 112 of the 174 units. For D={x<0}, put y=−x and Y=sum_D y. Hence sum_D y(y+1)≤62, and Y≤31. For any vertex w in D put b(w)=sum of the positive x on its outside-set neighbors. It obeys

    sum_(z in N_D(w)) y(z) = 7y(w)−3+b(w).

For w with y(w)=m, let T be this neighbor sum and d its number of D-neighbors. The two-step descendants in D are disjoint and disjoint from w and its neighbors, by absence of triangles and squares. Each neighbor z of w produces weight at least 7y(z)−3−m in its other D-neighbors. Counting the root, neighbors and descendants thus gives

    Y ≥ m+8T−(3+m)d ≥ m+(5−m)T,

where d≤T. This is a weighted radius-two count, not an estimate on the entire spectrum.

If m≥5, T≥32 contradicts Y≤31. For m=2,3,4, the displayed inequality gives Y≥35,39,29 respectively. The first two contradict Y≤31; for m=4 the term y(y+1)−2y=12 improves that upper bound to Y≤25. Therefore all negative x equal −1. A head adjacent to u or v would have b≥8, hence T≥12 and Y≥49, so there are no negative heads either. For every remaining w in D, d_D(w)=4+b(w). In particular b(w)≤3 by the bound 31≥1+4d_D(w). The sum of the row-head and column-head defects of any grid position in D is at most this b(w).

## Size, connectedness and the first two possible orders

A minimum-degree-four graph of girth at least five has at least 17 vertices in each component by the radius-two ball bound. At orders 17 and 18 it must be 4-regular: for a vertex v the radius-two bound gives 1+4deg(v)≤n. At order 17, with adjacency F one has F²+F−3I=J. The two remaining eigenvalues are the conjugate roots of t²+t−3, each of multiplicity 8, which gives a trace of −4 including the valency 4. At order 18 one instead has F²+F−3I=J−P, where P is the fixed-point-free involution pairing sites not at distance at most two. On its 9-dimensional rational minus-space, F satisfies t²+t−4=0. That polynomial is irreducible over Q, impossible in odd dimension. Thus every component has at least 19 sites, and the cap 31 forces connectedness.

For |D|=19 or 20 the same bound 1+4deg(v)≤|D| forces 4-regularity, hence b(w)=0 everywhere on D. So every row and column occupied by D has a zero-defect head (eight contacts), and no site of D meets a positive-defect vertex anywhere outside the independent set. In the edge grid there is at most one adjacent site in each other row and in each other column. A 4-regular core must occupy at least five rows and five columns; if it uses exactly five rows, every pair of those rows is linked by a perfect matching of their core sites. The row sizes are then equal. Consequently order 19 needs at least six rows and six columns. At order 20 exactly five in either direction means four core sites per line in that direction.

The exact remaining budget for positive labels is

    sum_(x≥2, excluding u,v) x(x−1)/2 = 31−|D|.

We do not assume higher positive labels vanish: if |D|≥19, the remaining budget is at most 12, so x≥6 is excluded, but x=4 or 5 is not ruled out. Thus each line head touching the 19–20 core really must be checked for x=0; marginal contact histograms alone do not pin its position.

## Archive transfers and next test

The [seven-edit probe estimate](https://github.com/eliottcassidy2000/math/commit/2d1279ce8d70a5e9b443794cac149d342ab6a555) uses disjoint outward neighborhoods to force a hidden support; here the useful transfer is their **weight**, rather than their number. The [guard census on small girth-five cores](https://github.com/eliottcassidy2000/math/commit/a11beeb901602200d29434e4b7b9b9baa618bccf) suggests enumerating cores only after keeping the marked attachment, but its cubic cases do not apply to this degree-four screen. The [odd subdivision estimate](https://github.com/eliottcassidy2000/math/commit/66740967bd673e4eb73807ada91134a2799f0576) uses the same no-square contact uniqueness with different boundary weights; subdividing the defect core would destroy the equality d_D=4+b and is not a permissible move here. Next: test the order 19–20 cores against the two simultaneous row/column pencils, and keep the empty-core case separate.
