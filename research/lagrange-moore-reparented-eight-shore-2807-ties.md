# Reparenting the saved leaves cuts the far-side six-depth bound to 2807

Conditional on a degree-57 Moore graph, at most **2807** positive-distance ties at depth six suffice for the far endpoint. This combines [eight-shore component peeling](https://github.com/eliottcassidy2000/math/blob/ba9e01f49dd58a4fd6f5cae66fb4bfa89060c541/research/euclid-moore-eight-branch-peeling-depth-six.md) with [the independent rooted cut argument](https://github.com/eliottcassidy2000/math/blob/89f20e6e86b5e6ac0d65da87474f3b552f9e660e/research/lagrange-moore-eight-branch-far-2809-shallow-ties.md). With c components on eight full leaf shores, the exact construction uses 2800+c; it gives 2801 when c=1 (the same connected-case count obtained by deleting all 448 leaves, namely 3249−448). The 1730 target remains open.

## An eight-shore cover has at most seven components

Each component of the 448-vertex cover has the same number of vertices in each of eight shores, and at least seven per shore by the girth-five two-step check. Eight components would force all of them to have exactly seven per shore. In such a putative 56-vertex component, write D for adjacency and J_blk for the block-diagonal matrix with a 7×7 all-ones block for each shore. There is no two-step path to a distinct vertex in the same shore, because a perfect matching to each of the other shores goes back to the start. In any other shore, the one direct and six distinct two-step positions exhaust the seven vertices. Thus
```
D²+D = 7I + J − J_blk.
```
On the eight-dimensional shore-constant space D is the adjacency of K₈, with trace zero. On its 48-dimensional orthogonal complement the eigenvalues are the conjugate roots of t²+t−7, necessarily with equal multiplicities since the space is rational. Their sum is −1, giving trace −24 on that complement, contradicting the zero trace of the full D. Therefore c≤7.

## One entirely deleted component, and one bridge per saved leaf

Remove every leaf of one chosen component. In each other component save one leaf y, taking all saved leaves from the same selected shore. Let L be the deleted leaves. The projector P onto the −8 eigenspace is injective on R^L: the root forces mean zero for any kernel vector supported on L, and then its restriction to the eight-shore graph is constant on full components and zero on all punctured components. The mean-zero condition kills the sole full component. Hence the projected edges of any retained connected tree span the +7 affine kernel, as in the earlier proof.

Crucially, each saved leaf y has p_y in the span of the deleted columns: take a sum-zero linear combination of the all-ones vectors on its component and the entirely deleted one. Its quadratic form for 15P=7I−A+J/65 is zero, hence it lies in ker P by positivity. All its other nonzero entries lie in L. Thus keeping y as a *leaf* would give zero flow on its edge.

Instead, pick for each saved y a distinct branch outside the eight and use its perfect matching to find an outside leaf x_y adjacent to y. Detach x_y from its original tree-parent (the center of that outside branch) and attach it as a child of y. This remains a tree. The retained cut tests are:
* For an outside leaf x whose singleton is a cut, p_x is outside the deleted span: the root and its original branch-center equations force any extra coefficient on x in a kernel vector to vanish.
* For the saved y, its child cut now contains y and x_y. Its projection modulo the deleted span is p_(x_y), nonzero by the previous test.
* A branch-center cut projects, modulo deleted labels, to −7p_b−p_o plus or minus any attached or detached outside leaf terms. For a purported kernel vector of this form, the root equation still forces mean zero. An untouched outside center other than b exists (at most six outside branches were used), and at it the only nonzero neighbor in the support is o. The eigen-equation would force the coefficient −1 at o to vanish.

Take a generic rational −8 eigenvector vanishing on L so that every retained cut is nonzero. The induced weighted tree flow cancels its projected edge relations and certifies the full far kernel by the same common-displacement legal ties at denominator 64. The number of deleted leaves is 448−(c−1), so the tie count is 2800+c ≤ 2807. This reparenting only changes the comparison tree, not the dyadic addresses or the Moore graph.
