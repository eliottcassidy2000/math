# One extra pair: sharp leading constant and necessary panel geometry

[Euler's one-extra-pair construction](https://github.com/eliottcassidy2000/math/blob/839f463051ca86d09e7ef48734be387360f81ac6/research/euler-gilbreath-one-extra-pair-panel-linear-noise.md) gives the upper bound 3n−8−2p in p²-scaled units. The optimal scaled norm is in fact **3n+O(1)** uniformly for 0<p<1. Moreover, for all sufficiently large n, any optimum's unread graph consists of a star centered at the omitted singleton (possibly a single vertex) and disjoint bare triangles. This is a necessary shape classification, not an exact choice of star size or constant term.

## Universal bounded-potential estimate

Use Euler's notation for an unread target edge uv. Any linear decoder row has a potential vector alpha with alpha_i+alpha_j=1[ij=uv] on unread edges. Write q=alpha_r, T=sum alpha_i, e_i=1[i is an endpoint of uv], and D=n−2−p. The scaled row has pair contribution S−1 with S=sum_(i<j)|alpha_i+alpha_j|, singleton coefficients D(alpha_i−q)+e_r−e_i at i≠r, and empty coefficient
```
1+(1−p)T + (n−2p)D q − (n−2p)e_r.
```
It suffices to study decoders with every row cost at most 3n. For any triple the three inequalities 2|alpha_i|<=|alpha_i+alpha_j|+|alpha_i+alpha_k|+|alpha_j+alpha_k| imply, after summing over triples,
```
S >= (n−1)/3 · sum_i |alpha_i|.
```
Thus sum |alpha_i|=O(1), and the empty coefficient gives q=O(1/n), uniformly in p and the target. For a fixed set U of at most five vertices away from r, these bounds imply that its incident pairs to the outside contribute at least n sum_(i in U)|alpha_i|−O(1). Its own singleton coefficients contribute at least another n sum_(i in U)|alpha_i|−O(1). The first lower bound is the triangle inequality on cross pairs, with loss O(1) from total alpha mass; the second follows from D=n−O(1) and q=O(1/n). Therefore the total row norm is at least 2n sum_U|alpha_i|−O(1).

## Consequences for the unread graph

Unread incidence columns must be independent (otherwise a nonzero edge change has zero incident sums and zero total). A connected unsigned incidence matrix has rank v−1 in the bipartite case and v otherwise: the left kernel is the alternating sign on a bipartite component and zero on an odd component. Hence every component is a tree or a unicycle with an odd cycle. There are n−1 unread edges, so exactly one component is a tree.

- If r were in an odd unicycle, target a cycle edge there: alpha alternates with absolute value 1/2 around that cycle and on any attached trees, contradicting q=O(1/n).
- For any odd unicycle away from r, target a cycle edge. Three cycle vertices give a row cost at least 3n−O(1). If the component has four or more vertices, take four vertices of it, at cost at least 4n−O(1). In particular all unicycles of an optimal graph are bare triangles for large n.
- If the tree at r is not a star, choose an edge whose side away from r has at least two vertices. The potentials on the root side equal plus or minus q; on the other side they alternate with magnitude at least 1−|q|. Two vertices on that side force cost at least 4n−O(1). Thus the tree must be a star.

If the graph is just one star, there is no cycle row, so fix a target r-u. The root has alpha_r=q; the target leaf has 1−q, and all other leaves have −q. Put x=nq=O(1). The scaled pair cost is n(1+|x|)+O(1), the singleton cost is n(1+|1−2x|)+O(1), and the empty cost is n|x−1|+O(1). Since |x|+|x−1|>=1, the star also forces cost at least 3n−O(1).

The matching upper bound is Euler's explicit small-star-plus-triangles decoder. All constants above can be chosen independently of p in (0,1); the result concerns the scaled norm, so the unscaled norm is (3n+O(1))/p².

## Archive transfers

- [Quadratic noise at the square budget](https://github.com/eliottcassidy2000/abstract-structures/blob/6e33f1c3aab3def802728f3a39d2fca32d2273ff/abstract-concepts/gilbreath-two-name-panel-optimal-quadratic-conditioning.md): the marked root can force a quadratic penalty. The small q estimate makes precise why one extra read has to move the root off every odd cycle.
- [Exact small two-name shapes](https://github.com/eliottcassidy2000/math/blob/a03ef0473f6bb32b1fc4adf764a943ba592cca79/research/gilbreath-two-name-exact-three-through-eleven.md): a root-to-child bridge can become the limiting row. Here two exposed vertices on the far side of a bridge already force a larger leading constant.
- [Bridge ladder spanning-tree law](https://github.com/eliottcassidy2000/math/blob/e46bb3b0d147ab430a8f6a9b720d60e85bfdc31b/research/fermat-minimal-order-bridge-ladder-spanning-tree-law.md): retain the marked attachment when passing between components. In this panel, the attachment is exactly the omitted-singleton potential; ordinary edge count cannot predict its cost.

This is a deterministic synthetic inclusion-panel result, not a prime-run estimate or a proof of Proth–Gilbreath.
