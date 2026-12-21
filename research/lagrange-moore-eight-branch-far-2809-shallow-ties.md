# Eight branch shores yield at most 2809 far-side ties at depth six

Conditional on a degree-57 Moore graph, the farther-neighbor endpoint has a positive-distance certificate with at most **2809 ties at dyadic depth six**, improving the [seven-shore bound of 2857](https://github.com/eliottcassidy2000/math/blob/68d29534f6c90d27d4af1abe52ab353e42984e5d/research/gauss-moore-seven-branch-depth-six.md). The unrestricted optimal tie count 1730 is not attained by this bound.

Root the usual breadth-first tree at o. Across any pair of the 57 leaf shores there is a perfect matching (the unique common neighbor with the other branch center). Choose eight full leaf shores and let D denote the 7-regular induced graph on their 448 leaves. Every component of D projects onto all eight shores with the same size per shore, since the intershore maps are matchings. That size is at least seven: fix a vertex in shore i and a different shore j; its one immediate neighbor in j and its six two-step neighbors in j via the remaining six shores are all different, by girth five. Thus the component count c is at most eight.

Keep one leaf per component of D, all from a single one of the eight shores, and delete the other 448−c leaves. Let L be the deleted set. The retained tree uses 3249−448+c=2801+c≤2809 edges.

## Projector and all retained cuts

Use the [same weighted-flow and common-displacement reduction](https://github.com/eliottcassidy2000/math/blob/914eeb796a4554ce38313a8d0258abfde8344fd6/research/gauss-moore-weighted-tree-ties-depth-six.md): if the −8 projector P is injective on vectors supported on L and no retained tree-cut indicator projects into P(R^L), one generic −8 eigenvector vanishing on L is nonzero on every cut. Its signed tree flow yields a positive weighted spanning certificate with one legal mass-63 tie per edge and denominator 64. Write p_v=P e_v and note that any x with Px=0 obeys
```
(A−7I)x = 50 mean(x)·1.
```

* **Deleted support.** If x is supported on L, the root equation forces mean zero because no leaf touches o. Thus x is a 7-eigenvector on the induced deletion graph. In a 7-regular component, deleting a nonempty set makes every remaining component have spectral radius strictly below seven: equality in the maximum-degree bound requires a 7-regular component, which would be a whole original component. Each original component has a hole, so x=0.
* **A retained leaf inside the eight shores.** On L plus this one leaf, there is just one intact 7-regular component. Again the root forces mean zero. A supported 7-eigenvector must be constant on that sole component and zero elsewhere, hence is zero.
* **A retained leaf outside the eight shores.** On L plus that leaf the root again forces mean zero. Its own branch center is outside the support and sees precisely that single possible nonzero coordinate, so the eigen equation there sets the extra coordinate to zero.
* **Every center cut.** The full branch indicator projects to −7p_b−p_o, from P(A+I)=−7P. Removing any deleted leaves from that branch changes nothing modulo P(R^L). If the centered cut were zero modulo those columns, there would be a kernel vector x supported on L plus {b,o} with x_b=−7 and x_o=−1. At o its equation gives (A−7I)x(o)=−7+7=0, hence mean zero. Choose a branch center other than b outside the eight shores; its only nonzero neighbor in the support is o, contradicting its eigen equation. This works for full, partial and completely pruned branches.

This verifies every cut without a Schur complement and handles disconnected eight-shore covers. It uses neither the mass-fifty equality assumption nor a Hamilton cycle.
