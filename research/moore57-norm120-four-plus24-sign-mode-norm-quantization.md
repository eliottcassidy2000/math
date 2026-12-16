# Sign-mode transport gives a second norm test on the 24-word component

Continue the [4+24 triangle-factor packet](https://github.com/eliottcassidy2000/math/blob/7dcd02fdac3c948b39f7d5877699be0cfbcff66a/research/moore57-double32-four-plus24-four-triangle-factors.md) and the [bipartition-mode exclusion](https://github.com/eliottcassidy2000/math/blob/855373f7c90985b2f6270f716cecb1dd500b2bee/research/moore57-single32-surviving-deficiency-components-nonbipartite.md). Let tau be a nonconstant ±1 adjacency eigenvector on one connected 24-word cubic deficiency component, with eigenvalue lambda. Necessarily lambda=±1, since the case −3 has been excluded and 3 has only constants. Suppose its eigenspace on that 24-component is one-dimensional.

Let V be the 24-by-32 one-hot incidence across the four named fibers, and w=V^T tau. Then:

* The opposite 32-component must have a fiberwise centered lambda-eigenvector with every coordinate odd.
* Exactly **2, 8, or 14** of its 32 coordinates have magnitude three when lambda=1; for lambda=−1 the list is **2, 8, 14, or 20**.
* In particular the corresponding opposite 32 eigenspace cannot be one-dimensional and spanned by a sign vector, even after restricting to the fiberwise centered subspace. This is a new useful exclusion for candidate labeled components, not an assertion that every cubic component supplies a sign mode.

Proof: each entry of w is the sum of three signs, hence ±1 or ±3. Each fiber sums to zero because V reads each source vertex once in that fiber and tau is centered. The rectangular intertwiner makes w an eigenvector. Transposing gives that Vw is a lambda-eigenvector on the 24 side. By simplicity Vw=d tau, and d is an even integer: every source row sums four odd terms. Therefore ||w||²=24d is a positive multiple of 48. If l coordinates have magnitude three, this norm is 32+8l; thus l≡2 mod6. The total squared incidence budget is (7−lambda)·24, giving the two lists. A sign-line in the opposite centered eigenspace would force l=0 or 32, outside both lists.

If the other 24-component has no lambda-mode, the other small-block contribution vanishes by intertwining, so the rectangular block uses the full budget: l=14 at lambda=1, and l=20 at lambda=−1. In a cubic graph a +1 sign mode names a same-sign 2-factor and an opposite-sign perfect matching; a −1 sign mode swaps those roles. Thus these tests can be applied using a marked edge split rather than relying solely on the characteristic polynomial.
