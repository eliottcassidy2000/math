# Reflection spheres and exchanged sphere pairs in the Gaussian Fermat layer

December 10, 2026. [The link suspension model](harmonic_gaussian_fermat_layers_equivariant_suspensions_20261210.md) gives ordinary and fixed homotopy types. Keeping the involution on each summand gives a joint homotopy model, and in particular an exact integral conjugation module, with no need to infer it from separate Betti numbers.

## A doubled-graph theorem

Let \(A\) be a finite graph with \(c\) vertices, \(e\) edges, \(h\) nonempty connected components. Double every edge into two arcs and let \(\tau\) exchange the arcs of each pair while fixing every vertex. Write \(D(A)\) for the resulting \(C_2\)-complex. Its unreduced suspension, with fixed poles, has the equivariant wedge type
\[
 \Sigma D(A)\ \simeq_{C_2}\
 \bigvee^{h-1} S^1_{\rm triv}\ \vee\
 \bigvee^{c-h} S^2_{\rm refl}\ \vee\
 \bigvee^{e-c+h} (S^2\vee S^2)_{\rm swap}.
\]
The reflection sphere fixes a circle, and the two exchanged spheres have only the wedge point fixed.

Choose a spanning forest in \(A\). In each of the two lifts of a nontree edge, move both endpoints to the component root along a chosen first-layer forest path and its conjugate second-layer path, respectively. More precisely, do this as a homotopy of the attaching maps of the *free orbit* of edge boundaries; attaching along equivariantly homotopic maps gives an equivariant homotopy equivalence. The free edge pair has become two loops exchanged at the fixed root.

For a connected doubled tree, use the reduced suspension at the root. Adding a doubled edge to a new leaf adds the suspension of a circle whose halves are exchanged, a reflection sphere. Its intersection with the existing suspension is the vertical interval over the parent vertex (or a point at the root). The interval is fixed and contractible, so the equivariant homotopy pushout is a wedge at that interval up to equivariant homotopy. Basepoints can be moved to the root along a fixed path: the reduced suspension of the existing fixed vertex set is connected. This induction gives one reflection sphere per tree edge. A pair of swapped loops at the root gives a swapped pair of two-spheres. For disconnected \(A\), choose one fixed vertex in each component. The suspension of these \(h\) vertices is the fixed graph consisting of \(h\) paths between the two poles. Each component suspension attaches along its own path, a fixed contractible interval, yielding the additional \(h-1\) fixed circles and no coupling. All these claims may be made using finite equivariant CW pushouts; they do not assume that a free edge can be collapsed alone equivariantly.

In particular,
\[
 \widetilde H_1(\Sigma D(A);\mathbb Z)\cong\mathbb Z^{h-1}_{\rm triv},\qquad
 \widetilde H_2(\Sigma D(A);\mathbb Z)
 \cong \mathbb Z_-^{c-h}\oplus\mathbb Z[C_2]^{e-c+h}.
\]
There is an independent chain proof of the second statement: in degree one the module of the doubled graph is \(\mathbb Z[C_2]^e\), with incidence through augmentation. An integral spanning-forest change of edge basis reduces the incidence to a split forest part and \(e-c+h\) zero columns over \(\mathbb Z[C_2]\). The forest contributes the augmentation ideal on each of its \(c-h\) edges, precisely the integral sign module.

## The 1–3–5 link

In Hadamard's link graph every conjugate pair spans a vertical edge. Collapse all these disjoint equivariantly contractible edges. What remains is exactly the doubled graph on the midpoint addresses, with one address edge for each matching between different addresses. Prior to collapse the matching could be equal-sign or opposite-sign; after collapse both cases give an exchanged pair of parallel edges, while the fixed vertices retain their own addresses.

Write \(B\) for the preceding-prime bridge condition in the [link classification](harmonic_gaussian_fermat_layers_equivariant_suspensions_20261210.md), including the exceptional level \(k=6\). The exact equivariant summands per satellite are:

| Pairs \(c\) | \(B\) | Trivial circles | Reflection spheres | Exchanged sphere pairs |
|---|---|---:|---:|---:|
| 1 | either | 0 | 0 | 0 |
| 3 | false | 1 | 1 | 0 |
| 3 | true | 0 | 2 | 1 |
| 5 | false | 1 | 3 | 2 |
| 5 | true | 0 | 4 | 3 |

For example, with five pairs and no preceding bridge, the four fixed circles are of two different kinds: one survives ordinarily, while three are equators of reflection spheres. The other four ordinary two-spheres form two exchanged pairs and add no fixed loop. For a finite selection of satellites take the equivariant wedge of the displayed summands, by the common hub cone collapse in the link suspension model. This describes the selected Gaussian layer, not the full unit graph or existence of any further Fermat prime.
