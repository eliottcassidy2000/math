# The actual Habiro scalar comparison cannot preserve and exhaust cyclic towers

Fix an odd prime \(p\). Let \(R=\pi_0\operatorname{End}(\mathbf1)\) on the actual ordinary analytic affine Habiro chart of [Scholze, *Gestalten*, Proposition 13.4](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116), and let \(X=\operatorname{Spec}R\) be the **ordinary scalar affine scheme**. No identification of \(R\) with a classical or curved Habiro ring is needed.

Write \(A_r=H^1(G_\mathbf Q,\mathbf Z/p^r)\) and \(S_r=H^1_{\rm et}(X,\mathbf Z/p^r)\). There are compatible scalar marking homomorphisms \(\kappa_r:A_r\to S_r\). These are defined at every level: the connective unit calculation in [Session 126](https://github.com/eliottcassidy2000/math/commit/276ddfcf6392efed4344f68be176ecc0b5f3b93b) implies that every finite \(p\)-group representation admits an additive splitting on the chart, and [Session 122](https://github.com/eliottcassidy2000/math/commit/61e1166020120cdfa7720e1f15beee4f98529cba) turns its regular marking into an ordinary torsor with normal basis. Products and deck quotients commute with extracting these scalar torsors, giving additivity and agreement with coefficient reduction.

For \(r\ge2\), put \(K=\ker\kappa_1\) and \(L_r=\operatorname{im}(A_r\to A_1)\). The **reduction-visible part of the higher scalar cokernel** is the \(\mathbf F_p\)-vector space
\[
 C_r^{\rm red}=S_1/\kappa_1(L_r).
\]
It is a quotient of \(\operatorname{coker}\kappa_r\), and fits in the natural exact sequence
\[
 0\longrightarrow A_1/(K+L_r)\longrightarrow C_r^{\rm red}
           \longrightarrow\operatorname{coker}\kappa_1\longrightarrow0.
\]
Moreover, if \(V_r=\bigoplus_{q\ {\rm prime},\ 1\le v_p(q-1)<r}\mathbf F_p\) and \(\pi_r:A_1\to V_r\) extracts the corresponding cyclotomic coordinates, then
\[
                          A_1/(K+L_r)\simeq V_r/\pi_r(K).
\]
A choice of a generator at each tame conductor names the individual coordinates; the quotient is independent of those choices.

**Dichotomy.** Either infinitely many independent mod-\(p\) arithmetic classes disappear as ordinary scalar torsors, or the ordinary scalar \(p^2\)-level has infinitely many independent new reductions not coming from arithmetic \(p^2\)-characters. More precisely, if \(\kappa_r\) is surjective, every signature of shallow tame conductors in \(V_r\) occurs in the mod-\(p\) kernel. In particular \(\kappa_1\) cannot be injective while \(\kappa_2\) is surjective.

## 1. Scalar reductions are surjective

The [Artin–Schreier sequence on an affine of characteristic \(p\)](https://stacks.math.columbia.edu/tag/0A3K) gives \(H^2_{\rm et}(X,\mathbf F_p)=0\). Applying the constant coefficient sequence \(0\to\mathbf F_p\to\mathbf Z/p^{j+1}\to\mathbf Z/p^j\to0\) makes each one-step reduction \(S_{j+1}\to S_j\) onto. This does not assume \(X\) is connected or that \(R\) is Noetherian. Thus \(S_r\to S_1\) induces a surjection from the higher cokernel onto \(C_r^{\rm red}\). The displayed exact sequence is the image-kernel factorization of \(\kappa_1\), after quotienting by \(\kappa_1(L_r)\).

## 2. Arithmetic reductions remember the conductor depth

By Kronecker–Weber, the maximal abelian pro-\(p\) quotient of \(G_\mathbf Q\) is
\[
             \mathbf Z_p\times\prod_{q\ne p,\ p\mid q-1}
                               \mathbf Z/p^{v_p(q-1)}.
\]
This is the \(p\)-primary part of \(\widehat{\mathbf Z}^{\,\times}\), using the cyclotomic Galois action; the first factor comes from the place \(p\). See [Milne, *Class Field Theory*](https://www.jmilne.org/math/CourseNotes/CFT.pdf). Every continuous character into a finite group uses only finitely many coordinates. An order-\(p\) coordinate on a cyclic factor of depth \(a\) lifts through \(\mathbf Z/p^r\) precisely when \(a\ge r\): a lift of a nonzero value modulo \(p\) has order \(p^r\). The \(\mathbf Z_p\) coordinate always lifts. Thus \(L_r=\ker\pi_r\), proving the arithmetic quotient description. The intersection of these subspaces over all \(r\) is exactly the single \(p\)-adic cyclotomic line.

Already \(V_2\) has infinite dimension by Dirichlet, using \(q\equiv1+p\bmod p^2\). Taking any finite family of \(N\) such primes gives the rank budget
\[
          N\le\dim\bigl(\text{projection of }K
                  \text{ on those }N\text{ coordinates}\bigr)
                 +\dim C_2^{\rm red}.
\]
For example at \(p=3\), the depth-one conductors \(7,13,31\) give a three-dimensional budget. If none of their coordinates occurs in \(K\), at least three independent reductions at the ninefold-scalar stage cannot come from arithmetic ninefold markings. Conversely, if that scalar stage is exhausted, there are three killed arithmetic classes realizing arbitrary cubic signatures at those conductors; the killed classes need not be supported only on those primes.

Both alternatives concern ordinary marked scalar torsors. The result does not decide the actual kernel \(K\), does not identify an individual nontrivial scalar conductor marking, and is compatible with additive splitting of *all* underlying \(p\)-group representations on the analytic chart.
