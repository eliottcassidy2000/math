# Three equations are necessary and sufficient to hide tame test directions

Let \(k=\mathbf F_p\) for \(p\) odd and \(V=E\oplus ke_0\). By the [Plücker conductor theorem](fermat_actual_habiro_plucker_conductor_row_spaces_20261210.md), the largest tame row space inside \(L\le\Lambda^2 V\) is \(L_{\rm tame}\), the span of its decomposable bivectors. In every rank:

- Every \(L\) of codimension at most two equals \(L_{\rm tame}\).
- For every \(\dim V\ge4\), there are codimension-three \(L\) with \(\dim L/L_{\rm tame}=1\), and others with defect two. The former examples remain defective over every field extension; the latter split over the even-degree finite extensions.
- More generally, when \(c=\operatorname{codim} L>0\), every nonzero functional on \(L/L_{\rm tame}\) extends to a nonzero alternating form on \(V\) of rank **strictly below \(c\)**. Hence the obstruction quotient has low-rank witnesses class by class, not just one low-rank witness for the whole space.

These are statements about spaces of simultaneous tests, distinct from the [number of primes needed to realize a space and its marking](fermat_actual_habiro_conductor_site_minmax_20261210.md).

## A radical-cover argument

Let \(S=L^\perp\le\Lambda^2V^*\), a \(c\)-dimensional space of alternating forms, and take a representative \(B\in L_{\rm tame}^\perp\) of a nonzero class modulo \(S\). For each \(x\in V\) let \(Sx\) be the space of functionals \(A(x,-)\) as \(A\) runs through \(S\). The vectors \(y\) annihilated by \(Sx\) are exactly those with \(x\wedge y\in L\). Those bivectors are decomposable or zero, so \(B(x,-)\) vanishes on their common annihilator. Thus \(B(x,-)\in Sx\) for every \(x\). Conversely that condition implies \(B\in L_{\rm tame}^\perp\). This identifies the annihilator of the tame span with the algebraic reflexive closure of \(S\) in the alternating forms.

Equivalently the radicals of the forms in \(B+S\) cover \(V\). This is the affine-cover viewpoint of [de Seguins Pazzis, §2](https://arxiv.org/pdf/1406.3367), specialized here to alternating forms. No form in this affine coset is zero. With \(n=\dim V\), count nonzero vectors to get
\[
 p^n-1\ \le\ \sum_{A\in B+S}\left(p^{n-\mathrm{rk}(A)}-1\right).
\]
If all \(p^c\) forms had rank at least \(c\), the sum would be at most \(p^n-p^c<p^n-1\). If \(c>n\) the alleged rank bound is impossible without counting. Therefore some representative has rank \(<c\). Nonzero alternating ranks are even and at least two, proving automatic tame realizability in codimension one or two; the full ambient space has a decomposable basis.

In codimension three the required representative has rank two, so is itself a decomposable two-form on the dual space. In fact, letting \(t\) be the number of rank-two representatives of any nonzero missing class, the same count gives
\[
 t\ \ge\ 
 \left\lceil\frac{p^n-p^{n-1}+p^3-1}{p^{n-4}(p^2-1)}\right\rceil
 \qquad(n\ge4).
\]
Indeed the other representatives have rank at least four. In particular, each nonzero missing class forces on the order of \(p^2\) rank-two representatives in its affine three-flat. Having one rank-two representative is only necessary, not a sufficient test for failure.

## Sharpness, in all higher ranks

Inside a four-space \(W=\langle e_1,e_2,e_3,e_4\rangle\), write \(e_{ij}=e_i\wedge e_j\) and take \(Q(z)\mathrm{vol}=z\wedge z/2\). The span of \(e_{12}+e_{34},e_{13},e_{14}\) has restricted quadratic form \(Q(t,s,u)=t^2\); its decomposables span a plane, giving defect one at codimension three. For a nonsquare \(D\in k\), replace \(e_{13}\) by \(e_{13}+D e_{24}\). The restricted form is \(t^2-Ds^2\), whose isotropic vectors are precisely the \(u\)-axis over \(k\), giving defect two. Over even-degree extensions the binary form splits and its two null lines now span its binary part. The rank-one example remains rank one over any extension.

For larger \(V=W\oplus W'\), let \(L\) be the full inverse image of either three-space under \(\Lambda^2V\to\Lambda^2W\). The kernel has a decomposable basis in mixed and \(W'\)-only wedges; decomposables project to decomposables or zero, and those in the chosen three-space lift to \(W\) itself. Consequently the quotient by the tame span is unchanged and the codimension is still three.

Thus the largest non-realizable target dimension in rank \(r\ge3\) is exactly \({r+1\choose2}-3\). At smaller ranks every bivector is decomposable or zero. The argument does not classify all codimension-three failures: doing so would require treating the geometry of affine three-flats of dual alternating forms whose radicals cover \(V\).
