# One unit-total anchor repairs every registered matrix at a size-dividing prime

This is the nonsplit counterpart to [mixed-trace completeness over the reals](https://github.com/eliottcassidy2000/math/commit/190729d345f931a23f2cf4d8d1afd09816848a3a). The [unit-total single-board theorem](https://github.com/eliottcassidy2000/math/commit/25436e7d06c7a7c303b09f44d2d5f38af7b5f7a4) identifies a separate gauge for each board whose total is a unit. A single anchor is enough to align *all* boards, even ones with zero total and large individual fibers.

## Statement

Let R be a finite local ring whose residue characteristic divides n, and e the all-ones column. Fix an n-by-n anchor A with σ=e^T A e a unit. Suppose the ordinary uniform registration traces tr(BP) are known for a target board B. **Exactly 2n−2 additional scalar mixed traces tr(A P B Q) are necessary and sufficient to recover B**, for arbitrary R-valued B, with A known. The bound is exact even against adaptive choices of P,Q. The upper bound works over any local ring under the same unit assumptions, and uses only identity registrations and transpositions. It does not assume that the target size has an invertible constant-line projector or that the target total is nonzero.

If A is not supplied literally but is itself observed through the ramified unit-total single-board theorem, pick any compatible representative. The same procedure determines every target in that same frame. Hence the combined system is determined up to *one common* conjugation by I+t·ee^T under that theorem's field or finite-DVR hypotheses. The individual second coefficients of the other boards are not needed.

## Matched trees with one missing edge

Compare two candidate targets. Equality of ordinary traces makes their difference D=u e^T+e v^T with sum(u)+sum(v)=0. Indeed swapping two chosen entries of a permutation gives any four-corner contrast; vanishing of all these contrasts is precisely the stated additive form. Write c=e^T A (row), r=Ae (column); the mixed trace of D is

    tr(A P D Q) = c P u + v^T Q r.

Both c and r have nonconstant residue vectors: if all n entries of either were equal modulo the maximal ideal, their sum would be zero there, contrary to σ a unit. For each vector connect two labels if their values differ by a unit. Each graph is complete multipartite on its distinct residue classes, and is connected.

Include the baseline (P,Q)=(I,I). Take a spanning tree for c, omit one leaf edge at a vertex i, and use (swap(edge),I) on every remaining edge. Take a full spanning tree for r and use (I,swap(edge)) on all of it. This uses 1+(n−2)+(n−1)=2n−2 mixed reads. Differencing from the baseline and dividing by each unit edge contrast recovers the u-difference on that edge of the first tree, and the v-difference on each edge of the second.

If all observed mixed differences vanish, v is constant and u is constant away from the chosen leaf i. Thus D=t·ee^T+δ·e_i e^T. The plain trace and baseline mixed trace give

    n t + δ = 0,
    σ t + c_i δ = 0.

The determinant σ−n c_i up to sign is a unit. Therefore t=δ=0 and the reconstruction is exact. The leaf deletion matters: retaining both full trees would waste one scalar. The same elimination yields a decoder for arbitrary observations by subtracting any representative of the known trace class first.

For the lower bound, normalize u_n=0 and use sum(u)+sum(v)=0 to determine v_n, leaving 2n−2 free coordinates over R. Every trace fiber consequently has |R|^(2n−2) members. Each mixed scalar has at most |R| responses, so even an adaptive decision tree needs depth at least 2n−2. This lower bound is for arbitrary targets given only their ordinary traces, not for a smaller binary-input subset over an odd ring or after extra target coefficients are already known. Over F₂ it applies directly to all binary boards.

## Checks and scope

A nonunit anchor can fail badly: in characteristic dividing n take A=I, so tr(A P B Q)=tr(B QP) supplies only more ordinary traces. In particular B=0 and B=ee^T then agree on every such read. The unit-total hypothesis gives a usable reference, not a claim of a global Frobenius or shtuka construction.

Independent checks used sixteen explicit unit-total anchors per (n,modulus) with (n,q) equal to (2,2),(2,4),(2,8),(3,3),(3,9),(4,2),(4,4),(6,2). For each anchor enumerate u_n=0 and v_n=−sum(u)−sum(v_1,…,v_(n−1)), then compare the mixed read vectors for injectivity. The numbers of checked difference states were respectively 64,256,1024,1296,104976,1024,65536,16384. Everything is integral arithmetic; the [integral matching atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/959a7f203fddbccd3f4333c003067ae9bc87677e) is the source of the contrast-versus-projector distinction.
