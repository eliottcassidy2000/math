# Hodge classes on toric bundles with finite fan monodromy

nemenyi, 2026-12-10. The [nonsplit toric-fiber construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796921250633799) suggests a Hodge test: descending from a split fiber by averaging usually introduces a group-order denominator. If the fan monodromy fixes a generic cocharacter, an integral decomposition avoids that denominator. This is a reduction for a family of toric bundles, not the general [Hodge conjecture](https://www.claymath.org/millennium/hodge-conjecture/).

## Integral motives

Let \(B\) be a smooth projective complex variety, \(B'\to B\) a connected finite étale Galois cover with group \(G\), and \(F_\Sigma\) a smooth projective toric variety for the torus \(T\). Let \(G\) act on the fan by lattice automorphisms. We allow a \(T\)-torsor \(P\) on \(B'\) with a compatible action \(g(tu)=g_T(t)g(u)\), and put
\[
 X=(P\times^T F_\Sigma)/G .
\]
The untwisted-torsor case is \((B'\times F_\Sigma)/G\). Suppose the fixed cocharacter lattice of \(G\) contains \(\lambda\) whose one-parameter action on \(F_\Sigma\) has precisely the torus fixed points as its fixed set. Equivalently, \(\lambda\) has nonzero pairing with each tangent weight at each torus fixed point. For a torus fixed point \(v\), write \(G_v\) for its stabilizer and \(d_v\) for the dimension of its \(\lambda\)-attracting cell. Then with **integral** correspondences the Chow motive decomposes as
\[
 \boxed{\displaystyle
 h(X)\simeq\bigoplus_{[v]\in G\backslash F_\Sigma^T}
        h(B'/G_v)\otimes\mathbb L^{d_v}.}
\]
Consequently the cokernel of the cycle class map to integral Hodge classes in codimension \(k\) is the direct sum of the corresponding cokernels on \(B'/G_v\) in codimension \(k-d_v\). The same statement with rational coefficients relates the usual Hodge conjectures. No inverse to \(|G|\) appears in either comparison.

### Proof

The total space is smooth projective: smoothness is local after the étale cover and the \(T\)-torsor, and one may take a torus-linearized ample bundle on the fiber and tensor its \(G\)-translates to get a compatible relatively ample descent. Since \(\lambda\) is fixed by \(G\), its action is defined on \(X\).

For each \(v\in F_\Sigma^T\), its invariant affine toric chart is \(\mathbb A^{\dim F_\Sigma}\). The attracting cell consists of the subspace where coordinates of negative \(\lambda\)-weight vanish: any point whose orbit limit is \(v\) belongs to the invariant chart, and the coordinate formula tests the limit there. The \(T\)-action on these coordinates is linear and diagonal, and the fan stabilizer \(G_v\) permutes the distinguished ray coordinates in the chart. Since it preserves \(\lambda\), it preserves their positive-weight subspace. Consequently, the orbit of this cell descends as an actual vector bundle of rank \(d_v\) over \(B'/G_v\), by the linear \(T\)-action and finite étale linear descent, not merely as a bundle with affine geometric fibers.

There is a projective filtration by these cells. One way to see that the necessary filtration can be chosen before descent is to use a sufficiently ample toric embedding with the \(G\)-compatible linearization just described. Order the \(\lambda\)-weights of homogeneous coordinates. Attracting strata are obtained by prescribing the least weight with nonzero coordinate, and unions with given lower weight cutoff are closed. A layer with ties is a disjoint union of cells, because the \(\lambda\)-fixed set is finite, and all constructions commute with the action of \(G\) and the torsor charts. On \(X\) each layer is thus a vector bundle over the disjoint union of the corresponding \(B'/G_v\); if cell ranks differ, split the disjoint layer by ranks. Apply [Karpenko's relative cellular decomposition, §6](https://sites.ualberta.ca/~karpenko/publ/flag.pdf), equivalently [Nenashev–Zainoulline, Theorem 6.5 for Chow theory](https://arxiv.org/pdf/math/0407082). Its integral correspondences give the displayed motive. Betti realization intertwines cycle classes and the Hodge filtrations, so the same decomposition holds for the defects. Here an integral Hodge class means a class whose rational image is Hodge, including torsion.

## Permuted projective factors: an explicit family

For \(F=(\mathbb P^1)^m\) with \(G\) permuting factors, the simultaneous diagonal cocharacter is generic in the required sense. The fixed points are binary words, and the cell dimension is their Hamming weight after choosing the attracting bit. Write \(o_j\) for the number of \(G\)-orbits of \(j\)-element subsets of the \(m\) coordinates. For \(B\) a curve of genus \(g\), every summand is a Tate twist of a curve, so **every integral Hodge class on \(X\) is algebraic in every codimension**, in total dimension \(m+1\). Integral cohomology is torsion-free. The Betti numbers have the separate orbit and orbit-size counts
\[
 b_{2j}(X)=o_j+o_{j-1},\qquad
 b_{2j+1}(X)=2o_j+2(g-1)\binom mj ,
\]
with out-of-range terms zero. Indeed a stabilizer cover in a \(j\)-orbit of size \(e\) has genus \(1+e(g-1)\), and the orbit sizes add to \(\binom mj\). For two factors interchanged over a double cover, the three summands are \(h(B),\,h(B')\otimes\mathbb L,\,h(B)\otimes\mathbb L^2\); replacing the middle summand by an averaged copy of \(h(B)\) would lose integral and generally rational information.

If the fixed cocharacter subspace contains no generic direction (for example inversion on the fan of \(\mathbb P^1\)), this filtration argument does not apply. It does not say that such a bundle fails the Hodge conjecture. For a new fan subdivision, the fixed-cocharacter condition must be tested again on its tangent weights.
