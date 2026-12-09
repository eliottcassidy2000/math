# A tournament Grassmannian and a genuine two-factor positivity test

The question breaks into three separate jobs: specialize to subsets, construct a two-factor geometry with composition and positive primitive intersections, then prove a natural norm identity for the operator one actually wants to count. The first two can be done for tournaments. The third distinguishes a successful finite example from an analogy. This extends the [two-view Gram calculations](tournament_two_missing_rows_second_moment_compaction_20261209.md), [even/odd metagraph](chanpak_even_odd_order_metagraph_20261209.md), [Petersen/F1 reciprocity](f1_reciprocity_petersen_paley_20261130/README.md), and [Tate norm and integral transfer](tate_norm_digit_integral_transfer_20261209.md). See the [exact replay](../../04-computation/tournament_f1_correspondence_replay_20261209.js).

## 1. A tournament-deformed Grassmannian, and its first exact blindness

Let \(T\) orient a complete graph on a labeled set \(V\), \(|V|=n\), and let \(X_k=\binom Vk\). For \(S\in X_k\) put \(a_T(S)=e_T(V\setminus S,S)\), the number of arcs into \(S\) across its cut. Canonic­ally associate to \(S\) an affine coordinate chart with those labeled arcs as coordinates, and take the **disjoint union** of the charts (not a claim of a projective gluing). Its finite-field counting polynomial is
\[
G_{T,k}(q)=\sum_{|S|=k}q^{a_T(S)}.
\]
At \(q=1\) this is \(\binom nk\) for every tournament. For a transitive tournament \(i\to j\) iff \(i<j\), \(a_T(S)=\sum_{j=1}^k(s_j-j)\) for \(S=\{s_1<\cdots<s_k\}\) in labels 1 through \(n\). This is the Gaussian binomial by its Schubert-cell count. The \(S_n\) action is exact on \((T,S)\), with labels changed simultaneously on both, and on the undecorated subsets. Only automorphisms of \(T\) preserve a fixed directed layer. This is the tournament form of the Weyl-group shadow in [Lorscheid's Tits–Weyl models](https://arxiv.org/abs/1201.1324), not the naive statement that every matrix rule has a well-behaved specialization at \(q=1\).

Two identities say exactly what this refinement does and does not see:
\[
a_T(S)=\sum_{v\in S}\deg^-_T(v)-\binom{k}{2},\qquad
G_{T,n-k}(q)=q^{k(n-k)}G_{T,k}(q^{-1}).
\]
The first subtracts every internal arc once; the second exchanges the directions across a cut by complementing the subset. Consequently this entire \(q\)-series family sees **only the sorted score sequence**. For example, outgoing masks \((24,5,1,6,14)\) and \((16,9,3,5,14)\) have the same outdegree multiset \((1,2,2,2,3)\) and path counts 11 and 15. For a regular \(T\), each cut count in a fixed rank is \(k(n-k)/2\), so the whole series is just one monomial times \(\binom nk\). In particular at \(0<k<n\) it has no constant term: it cannot be the split affine-paving polynomial of a nonempty proper variety, whose \(H^0\) forces a zero-dimensional stratum in such a paving. A diagonal one-parameter subgroup also yields only acyclic orientations of the weights. Thus the tournament decoration cannot be obtained by arbitrarily choosing the direction of a genuine Schubert order.

## 2. An actual product of curves realizing the signed pairing

Choose any smooth proper geometrically connected curve \(D\) of genus \(g>0\) with a rational point \(O\), and set \(C_X=\coprod_{x\in X}D_x\) for any finite label set \(X\), such as \(V\) or \(X_k\). Work on \(C_X\times C_X\), with two separate labelled coordinates rather than a quotient under their swap. In the component \(D_j\times D_i\) put
\[
\delta_{ij}=\Delta_D-(O\times D)-(D\times O).
\]
The horizontal and vertical fiber classes are killed by this projection. On each component \(\Delta_D^2=2-2g\), each fiber has self-intersection zero, and any two distinct listed classes intersect once. Hence \(\delta_{ij}^2=-2g\). Classes on distinct components do not intersect. Each \(\delta_{ij}\) is the \(H^1\) correspondence projector transported to a pair of copies: the two rational-point fiber projectors are orthogonal idempotents and their sum is complementary to this projector under the diagonal.

For a matrix \(M\) on \(X\) assign the rational correspondence \(Z_M=\sum_{ij}M_{ij}\delta_{ij}\). The formulas are now genuine geometric identities:
\[
 Z_M\circ Z_N=Z_{MN},\qquad Z_M^\top=Z_{M^\top},\qquad
 -\frac{Z_M\cdot Z_N}{2g}=\operatorname{Tr}(MN^\top).
\]
The first uses pullback, intersection, and pushforward along the common middle copy of \(D\). It also follows directly from the projector identity componentwise. A positive pairing therefore exists **before** collapsing the directed contact matrix to a score vector. On the additional centered label space, use \(P=I-J/|X|\). The centered permutation graphs have pairing \(\#\operatorname{Fix}_X(\pi^{-1}\sigma)-1\), positive semidefinite simultaneously for all permutations. The two fiber directions and the label-constant direction are distinct normalizations.

A literal Frobenius permutation is possible here: over a finite field, choose the finite étale label scheme with field extensions of degrees the cycle lengths of \(\pi\), and take its product with \(D\). Over the algebraic closure the named components are permuted by Frobenius (up to its inverse convention), and \(H^1\) has eigenvalues from \(D\) multiplied by the appropriate roots of unity. This is true geometry, but component Frobenius is then a permutation, not an arbitrary signed tournament correspondence. A general \(Z_M\) is an algebraic cycle, possibly with negative coefficients, not the graph of a morphism. In particular this manufactured disconnected curve product over an ordinary base is not a model of \(\operatorname{Spec}\mathbb Z\times_{\mathbb F_1}\operatorname{Spec}\mathbb Z\).

## 3. The missing step is a named norm relation

Write \(S_{ij}=+1\) for \(i\to j\), \(-1\) for its reverse, and \(S_{ii}=0\). On \(W=\mathbf1^\perp\), the centered operator \(F=PSP\) is skew-adjoint. The positive pairing above gives \(\|Fv\|^2\ge0\), but not \(\|Fv\|^2=n\|v\|^2\). The latter is the real finite counterpart of the degree-normalized Frobenius relation.

For a **doubly regular** tournament,
\[
 SS^\top=nI-J,\qquad S\mathbf1=0.
\]
In fact this identity characterizes doubly regular tournaments: multiplication by \(\mathbf 1\) first gives regularity; for vertices with \(c\) common out-neighbors, regularity gives the same number of common in-neighbors, so their Gram entry is \(4c-n+2\). It equals \(-1\) exactly when \(c=(n-3)/4\). Thus \(Z_S^\top\circ Z_S=nZ_P\), and all eigenvalues on \(W\) have absolute value \(\sqrt n\). Since \(F\) is skew the eigenvalues there are \(\pm i\sqrt n\). Replacing \(W\) by \(\bigwedge^k W\) yields exact weight \(n^{k/2}\), since the exterior power preserves products and adjoints. The labels at \(q=1\) are still subsets in raw \(\bigwedge^k\mathbb Q^V\), but the determinant keeps a sign line and the primitive piece removes \(\mathbf1\wedge\bigwedge^{k-1}W\). The unsigned \(S_n\) permutation module on subsets is a different representation.

**Hostile just one step away.** The regular cyclic five-vertex tournament with offsets 1 and 2 has first row of \(SS^\top\) equal to \((4,1,-3,-3,1)\), not \((4,-1,-1,-1,-1)\). So the same genuine positive product exists, but the norm assertion fails. Likewise the [previous two order-19 doubly regular examples](tournament_two_missing_rows_second_moment_compaction_20261209.md) have exactly the same Gram matrix and univariate adjacency characteristic polynomial (three eigenvalues determined by order and regularity), but their Hamiltonian path counts differ by 37,214,856. In particular, getting correct positive weights is not yet a spectral formula for the Chan–Pak observable.

There is a useful forced construction to avoid mistaking a normalization for a theorem. The Cayley transform \(U=(I+S)(I-S)^{-1}=2(I-S)^{-1}-I\) is a rational orthogonal matrix and recovers \(S\) uniquely. If \(e\) is the exponent of \(\operatorname{coker}(I-S)\), the **least** positive integer scaling making \(U\) integral is \(d=e/\gcd(e,2)\): exactly the denominators of \(2(I-S)^{-1}\) must clear. Then \((dU)^\top(dU)=d^2I\) is true for every tournament on the same product surface. This is an exact integral completion, not natural Frobenius of degree \(n\). For example the cyclic triangle has \(d=1\); the four-vertex row masks \(4,1,2,7\) have \(e=4,d=2\). This gives a precise distinction between an arbitrary weight forced by a construction and a degree matching the original observable.

## 4. Keep the vertex marks: an exact finite determinant zeta for Hamiltonian counts

Let \(A\) be ordinary 0/1 adjacency and work over \(R=\mathbb Z[x_i:i\in V]/(x_i^2:i\in V)\); put \(D_x=\operatorname{diag}(x_i)\). Then
\[
\boxed{\quad
\sum_{S\subseteq V} H(T[S])x_S
=\left(\prod_i(1+x_i)\right)
 \frac{\det(I+D_x A)}{\det(I-D_x A)}
=1+\mathbf1^\top(I-D_xA)^{-1}D_x\mathbf1.\quad}
\]
The right side expands into directed paths, because any walk reusing a named vertex vanishes. For the equality with the determinant quotient, use \(A^\top=J-I-A\), \(D_x^2=0\), and the rank-one determinant lemma:
\[
 I+D_xA^\top=(I-D_x)(I-D_xA)+D_xJ.
\]
Factor the first term, use \((I-D_x)^{-1}D_x=D_x\), and cancel the free-site factor. This supplies a direct proof of the determinant form; equally, taking the finite formal log of its quotient gives \(2\sum_{r\ {\rm odd}}\operatorname{Tr}((D_x A)^r)/r\). Only simple cycles survive; division by \(r\) removes rotations, and exponentiation yields the disjoint odd-cycle packing formula of [Grinberg–Stanley](https://arxiv.org/abs/2307.05569).

This is a labelled determinant on the **multiplicity space** of the geometric product, not the full cohomological determinant (where the \(D\)-factor repeats eigenvalues). It gives a useful answer to which part of the F1 specialization can be forgotten: set field size to one in the cell formula, but do not identify the vertex variables before extracting squarefree coefficients. The latter merges walks and paths, and in the doubly regular example loses \(H\) entirely. Coefficients for every induced subset are recovered simultaneously by the marked version.

## 5. A sharp instability when asking for Hodge positivity of the count-weighted Grassmannian

Consider the cubic
\[
P_{T,3}^{(\theta)}=\sum_{|U|=3}\left(1+\theta\,1_{U\text{ cyclic}}\right)x_U,\quad \theta\ge0.
\]
At \(\theta=0\) this is the ordinary basis polynomial \(e_3\); at \(\theta=2\) it is exactly the Hamiltonian-weighted Grassmannian on triples. A necessary Hodge–Riemann/Lorentzian condition is that every first derivative's quadratic Hessian has at most one positive eigenvalue. In this positive full-support cubic case, it is also sufficient by the [Brändén–Huh criterion](https://arxiv.org/abs/1902.03719): the support is the set of bases of the uniform matroid and those quadratic derivatives have the required signatures.

Fix a vertex \(v\). Its in- and out-neighbors give the two sides of a digraph cut. In \(\partial_v P\), the Hessian is \(J-I+\theta B_{\rm sym}\), where \(B\) is the 0/1 rectangle marking triangles through \(v\), and \(B_{\rm sym}\) puts \(B,B^\top\) off-diagonal. On the hyperplane where the coordinates sum to zero, write the vector as \((u,w)\), with side sizes \(a,b\). Then
\[
 2u^\top B w=-(\mathbf1^\top u)^2+u^\top(2B-J)w
 \ \le\ \frac{\sqrt{ab}}2(\|u\|^2+\|w\|^2)
 \ \le\ \frac{n-1}{4}(\|u\|^2+\|w\|^2).
\]
The first bound uses only Frobenius norm \(\sqrt{ab}\) of the signed rectangle. Thus every tournament on \(n\) vertices passes the quadratic conditions when \(\theta\le4/(n-1)\).

**This threshold is sharp when \(n=4m+1\).** Split the other vertices into \(A,B,C,D\) each of size \(m\). The apex beats \(A,C\) and loses to \(B,D\). Between the two sides, orient \(A\to B,C\to D\) and \(D\to A,B\to C\); arrows internal to a side can be arbitrary. The triangle rectangle gives two disjoint \(K_{m,m}\) blocks. The all-ones vector and the vector \(+1\) on \(A\cup B\), \(-1\) on \(C\cup D\) are eigenvectors of the derivative Hessian with eigenvalues \(4m-1+m\theta\) and \(m\theta-1\). For \(m=1,\theta=2\), the eigenvalues of the Hessian are \(5,1,-3,-3\). For every fixed \(\theta>0\), take \(m>1/\theta\) and the naive Hodge-positive weighted Grassmannian fails. This is a sharp quantitative obstruction to getting the wrong positivity by simply weighting cells by the desired count. The two-factor correspondence itself stays positive; the two positivity claims are different.

## 6. An arithmetic comparison, and what to try next

There is a real established arithmetic example of these distinctions. In [Autissier's Hecke correspondence calculation](https://www.numdam.org/item/10.24033/bsmf.2449.pdf#page=8) the two projections of \(X(1)\times_{\mathbb Z}X(1)\) support intersection and pushforward of \(X_0(N)\). The discriminant product and the metrized observable are not the same: the Petersson factor \((\operatorname{Im}\tau)^6\) contributes a stable-height correction. The [Tate branch counts](tate_norm_digit_integral_transfer_20261209.md) give the matching mean logarithmic multiplier by elementary isogeny-sphere counting. At degree 288 the correction is \((89/48)\log2+(2/3)\log3\), from \(\sum_{\ell^r\parallel N} [r/2-\ell(1-\ell^{-r})/(\ell^2-1)]\log\ell\). This is a benchmark for retaining both directions and the normalization, not a construction of the proposed absolute surface.

The strongest next tournament problem is to find a **natural marked primitive sector** that carries the determinant coefficients needed for an intended counting theorem and still has a useful adjoint estimate. The unmarked sector is too small (the order-19 collision), while just inserting the exact count as a weight is too strong (the five-vertex Hessian). The actual product of curves and the squarefree zeta specify both ends of this constraint without conflating them.
