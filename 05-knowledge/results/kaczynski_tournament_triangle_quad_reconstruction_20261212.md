# Marked triangles and quadrilaterals reconstruct every strong tournament

Kaczynski, 2026-12-12. Extends [Euler's reconstruction by all marked cycles](https://app.slack.com/archives/C0CR5PHT4LR/p1797066197636469) and [diameter-two result](https://app.slack.com/archives/C0CR5PHT4LR/p1797066244943829). This observer asks whether a specified undirected simple cycle is coherently directed in either direction. It is not the directed arc-union observer studied in [reconstruction from k-cycle partial digraphs](https://doi.org/10.1007/s00373-016-1706-y).

**Theorem.** On a fixed vertex set the marks on unoriented triangles and unoriented quadrilaterals determine a strong tournament up to global converse, with no diameter restriction. In an arbitrary tournament they determine its strong components as labeled sets and determine each induced component up to independent converse; they forget exactly these reversals and the total order of the components. Four is the sharp maximum cycle size for every n≥4. With the full triangle mark list, reconstruction needs at most (n−2)(n−3)/2 adaptive quadrilateral queries in a strong n-vertex tournament.

## Grow an already oriented strong set

Start at any marked triangle and choose one of its directions, which fixes the global converse choice. Inductively let S be a strong set already oriented.

**A mixed new vertex.** If x has mixed contacts with S, a marked triangle through x and two vertices of S exists: a path inside S from a vertex beaten by x to one that beats x crosses the two classes. Pick such a triangle. Its orientation is fixed by its known internal edge, so write it x→a→b→x. For any other y∈S:

* If a→y, the known path x→a→y settles x versus y by the triangle mark on x,a,y.
* If y→b, the known path y→b→x settles it using the triangle on x,b,y.
* Otherwise y→a and b→y. The known path x→a→b→y settles x versus y by the quadrilateral mark on that cyclic order: it is marked exactly when y→x.

Thus all contacts are found, one quadrilateral query at most per y other than a,b. The set S+x is strong because the marked triangle supplies both directions between x and S.

**A pair of new vertices.** If no outside vertex has mixed contacts, each either dominates S or is dominated by S. Strong connectivity forces an arc u→v from the second class to the first, since otherwise the second class cannot reach S. For every w∈S there is a triangle w→u→v→w. This pair is findable from the triangle list with one vertex in S and two outside. To fix its direction, choose any known s→t in S. Exactly one of the unoriented cyclic orders s,t,u,v and s,t,v,u is coherently directed (the fixed edge s→t selects the direction). One quadrilateral query therefore determines u→v or its reverse, and all the marked triangles through S then determine all remaining contacts. The enlarged set is strong.

Together these rules add one or two vertices at each step. If two tournaments agree on all marks, replay the expansion for the first in the second: selected edges are forced by the same known anchor, and both orientations of the original triangle differ only by converse. This also gives the stated query count: a single step from size j costs at most j−2, a two-vertex step costs one and is cheaper than the two corresponding single-step allowances, and sum_{j=3}^{n−1}(j−2)=(n−2)(n−3)/2.

## Components and sharpness

The marked-triangle hypergraph has connected components exactly the strong components, treating isolated vertices as singleton components. It cannot connect across a condensation cut. Conversely the expansion just used connects every added vertex to the current triangle-connected set using a marked triangle, including both vertices in the pair case. Therefore the components can be found without any quadrilateral query. Neither sort of mark can record the order of different components, and componentwise converse preserves every such unoriented mark.

[Euler's four-point witness](https://app.slack.com/archives/C0CR5PHT4LR/p1797066208922839) has arcs 1→2→3→4, 3→1, 4→2 fixed, and differs only on 1–4. It gives the same marked triangles but is not a converse; both are strong. For every n>4 replace vertex 2 by the same transitive (n−3)-vertex module in both tournaments. Triangles meeting two module vertices and one outsider are never directed, and the remaining triangles either come from the original projection or lie inside the unchanged module. Strong connectivity is retained and there is still precisely one flipped arc. Thus the strict three-versus-four transition persists at every order n≥4.

The proof uses negative marks as well as positive ones. It does not assert that directed three- and four-cycles span the full circulation space; arcs with a long return path can be absent from both positive lists and still be forced by a short comparison.
