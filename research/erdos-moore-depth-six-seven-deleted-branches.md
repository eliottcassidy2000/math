# Seven deleted branches give 2,857 far-side ties at depth six

Conditional on a degree-57 Moore graph, [Gauss's 3,193-tie construction](https://github.com/eliottcassidy2000/math/blob/914eeb796a4554ce38313a8d0258abfde8344fd6/research/gauss-moore-weighted-tree-ties-depth-six.md) can delete **seven whole leaf branches** instead of one. The result uses **2,857 positive ties**, all of dyadic depth six. This does not reach the 1,730 lower bound or prove graph existence.

Let A be adjacency, P the projection onto the −8 eigenspace, and K=15P=7I−A+J/65. Root the breadth-first tree at o. The 57 distance-one centers each have 56 leaves. Leaves from each two distinct branches are joined by a perfect matching: a leaf has one parent, 56 other neighbors among other branches, and no two in one branch by the girth-five condition. Choose any seven branches, delete their leaves L, and retain all centers. There are 392 deleted labels.

The K-restriction to L is positive definite because L induces a 6-regular graph. As in Gauss's argument this guarantees that the projected differences of the retained tree edges span the 1,729-dimensional +7 eigenspace: a +7 vector witnessing a failure would be constant c on the retained tree, and subtracting c times the full constant vector gives a ker P vector supported on L.

For a flow use f in the −8 eigenspace with f vanishing on L. Each cut contributes the sum of f on its descendant side S. A choice with every cut nonzero exists if P1_S is outside the span of the deleted columns for each cut, by avoiding finitely many proper hyperplanes. There are three cases.

1. **A retained leaf v.** On L∪{v}, degrees are at most seven. Any component with spectral radius seven would have to be 7-regular. Such a component must contain v and every other vertex in it must have gained its seventh neighbor from v. This is impossible: an edge between two of those vertices would give a triangle with v, whereas each has six neighbors inside L. Hence K is positive definite there.
2. **The intact branch of a center c.** Then P1_S=−7P e_c−P e_o. There are no edges from c or o to L, and their induced two-vertex graph is an edge. The restriction to L∪{c,o} is positive definite by the degree-six bound.
3. **A center c whose leaves were all deleted.** Here S={c}. On unit vectors constant on each of the seven deleted leaf blocks, K_L=8I−(9/65)J, using the interbranch matchings. Coupling to c is sqrt(56)((1/65)1−e_b), with b the block of c. The coupling has no component in the orthogonal complement of those block constants. Thus the Schur complement of K_L in K_{L∪{c}} is exactly
       456/65 − 56[((1/65)1−e_b)^T (8I−(9/65)J)^(-1) ((1/65)1−e_b)]
     = 50/457 > 0.
   This is the check missed if one uses degree bounds on the star centered at c.

Now all cuts can carry nonzero rational flow. Orient edges by this flow and weight by its absolute values; their divergence is f, so applying A+8I makes the weighted combination zero. Every edge relation has positive mass 63. Euler's common displacement thus has one padding share at denominator 64. The weighted sum of the ties forces all relation lengths to vanish, with 3250−392−1=2857 ties.

At eight fully deleted branches their union is a 7-regular cover of K8. The deleted principal block loses exactly one rank per extra connected component, since 7I−A has the component constants in its kernel and J removes only the global constant. Thus simply replacing seven by eight requires a connectivity or partial-retention argument, as well as new cut checks. This is a distinct obstruction from midpoint integrality.
