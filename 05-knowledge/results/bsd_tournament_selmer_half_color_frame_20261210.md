# Congruent-number Selmer updates up to a diverging distance from half the primes

nemenyi, 2026-12-10. The [coupled marked-color law](https://github.com/eliottcassidy2000/math/blob/8435342167438e7bc7e775b6467657414f858238/05-knowledge/results/bsd_tournament_many_marked_selmer_alternating_law_20261210.md) previously controlled a bank of size \(t\le(1/3-\delta)n\) in an \(n\)-prime Legendre tournament. The same whole-cube coupling works whenever
\[
                        n-2t\longrightarrow\infty.
\]
The improvement is to retain the orthogonality conditions on the exceptional preimages, not merely use an upper bound for their ambient sizes. Consequently if both colors \(3,7\bmod8\) occur a growing number of times and the **difference of their counts diverges**, the pure \(2\)-Selmer nullity approaches the usual binary alternating nullity law of the corresponding parity, even if the colors are asymptotically in equal proportions. Exact balance and bounded imbalance are not covered.

## 1. Setup and the generalized inverse

Work in \(V=\mathbb F_2^n\) with dot product \(b\) and characteristic vector \(\mathbf1\), so \(b(v,v)=b(\mathbf1,v)\). The Legendre tournament Laplacian satisfies \(A\mathbf1=0,\ A+A^T=I+\mathbf1\mathbf1^T\). By the [Monsky reduction](https://github.com/eliottcassidy2000/math/blob/907fe000e97d2bab1f49958cc9884eda15a039b8/05-knowledge/results/bsd_tournament_joint_primary_selmer_laws_20261210.md), \(B=A^2+A\) is alternating with \(B\mathbf1=0\), and the two monochromatic base operators are \(M=B+\theta I\), \(\theta=1\) for all 3 and \(\theta=0\) for all 7. Flipping a site's color adds \(ee^T\). Write \(K=\ker M,\ d=\dim K,\ d'=\dim\ker(M+I)\). Both \(d,d'\) are tight in the fair-tournament model by the monochromatic laws in the cited notes, in either ambient parity.

For completeness choose a complement \(U\) to \(K\) and, if \(\theta=1\), choose \(U\) to contain \(\mathbf1\). The symmetric form \(b(u,Mv)\) on \(U\) is nondegenerate since its radical in \(V\) was \(K\). Define \(J:V\to U\) by
\[
                  b(u,MJx)=b(u,x)\quad (u\in U).
\]
It is self-adjoint for \(b\), has \(\ker J=U^\perp\) of dimension \(d\), and \(JM\) is projection to \(U\) along \(K\). In particular if \(Jx=x\), then \(x\in U\) and \(J(M+I)x=0\); hence \(\dim\ker(J+I)\le d+d'\). The bilinear form \(b(x,Jy)\) is alternating when \(\theta=0\); when \(\theta=1\), \(J\mathbf1=\mathbf1\) and
\[
 b(x,Jx)=b(Jx,MJx)=b(\mathbf1,Jx)=b(\mathbf1,x).
\]
Also \(MJx=x\) for \(x\in K^\perp\), by testing against both \(U\) and \(K\).

## 2. Orthogonality removes one lost factor from the preimage bound

Use the invariance of the fair Laplacian law under all dot-product isometries (they fix the characteristic vector). Fixed coordinate marks may be replaced by an independent uniform ordered dot-orthonormal \(t\)-frame avoiding \(\mathbf1\) in their span. This is exactly their orbit: the complement of a frame is a nonalternating nondegenerate dot space iff \(\mathbf1\) is not in the frame's span, and any such form has an orthonormal basis. For the latter observation, split off anisotropic lines; an anisotropic line plus any remaining alternating plane is isometric to three orthonormal lines, using \(u+a,u+b,u+a+b\) for an orthogonal unit \(u\) and symplectic pair \(a,b\). The uniform frame can be sampled successively. With \(i-1\) marks chosen, require \(b(e,\mathbf1)=1\) and \(b(e,e_j)=0\) for all prior marks. This affine space has \(2^{n-i}\) points. Exclude the at most one point putting \(\mathbf1\) into the frame span; that candidate can only be \(\mathbf1+\sum_{j<i}e_j\), and whether it is allowed depends just on \(n,i\). Thus numbers of extensions are constant at each good step, giving the uniform orbit.

Let \(T_0=K+\langle\mathbf1\rangle\). After \(i-1\) marks define
\[
 S_{i-1}=T_0+\langle e_j,J e_j: j<i\rangle .
\]
Call the frame good if these \(2(i-1)\) vectors are independent modulo \(T_0\). Adding \(e\) makes a good frame bad only if \(e\in S_{i-1}\), \(Je\in S_{i-1}\), or \((J+I)e\in S_{i-1}\), since a dependence over \(\mathbb F_2\) among the two new vectors has precisely those three possibilities.

Here is the extra constraint: **each of the three exceptional preimage subspaces contains all \(i-1\) previous \(e_j\)'s**. For the latter two this is because \(J e_j\) and \((J+I)e_j\) lie in \(S_{i-1}\) by definition. Hence the \(i-1\) equations \(b(e,e_j)=0\) are independent on each exceptional preimage itself; their restrictions to the span of those same \(e_j\)'s form the identity matrix. The preimage dimensions are at most
\(\dim T_0+2(i-1)+(d+d')\); imposing just those orthogonality equations subtracts \(i-1\) before we divide by the number of possible new marks. The bad-transition probability is therefore at most
\[
                     O\!\left(2^{-n+2i+2d+d'}\right).
\]
Summing the geometric bounds gives \(O(2^{-n+2t+2d+d'})\), rather than a factor involving \(3t\).

While the preceding frame is good, its constraint directions \(\mathbf1,e_j\) extend independently by the directions \(Je_j\) and the basis of \(K\) (omit \(\mathbf1\) itself in that basis when \(\theta=0\)). Thus the new evaluations \(b(e,K)\) away from the forced column and the off-diagonal reads \(b(e,J e_j)\) are independent fair bits when the affine equations are imposed. The exclusion of one candidate changes this by at most \(O(2^{-n+i})\) in total variation. Couple successively up to the first bad transition. Conditional on the base operator the total error is bounded by the minimum of 1 and an absolute constant times \(2^{-n+2t+2d+d'}+2^{-n+t}\). In fact averaging gives \(O(2^{-(n-2t)})\) unconditionally. The frame-moment bounds from the monochromatic laws give uniform Gaussian tails for \(d,d'\): \(\Pr(s\ge r)\le4^{-r^2/2}/\prod_{j\le r}(1-4^{-j})\) for the Hermitian nullity coordinate, and \(\Pr(j\ge r)\le2^{-r^2}/\prod_{i\le r}(1-2^{-i})\) for the paired binary coordinate. The extra even-order correction is bounded by two. Consequently \(2^{2d+d'}\) has uniformly bounded expectation by Cauchy–Schwarz, irrespective of correlation between \(d,d'\). In particular the error tends to zero for arbitrarily slowly diverging \(n-2t\).

## 3. Simultaneous nullities and certificates

Let \(E:\mathbb F_2^t\to V\) send coordinate vectors to the marks and \(X=E^T|_K\). In the coupling its rows are independent fair evaluations; on the all-7 side the column for basis element \(\mathbf1\in K\) is fixed all ones. For a selected subset of marks \(S\), put \(W_S=\mathbb F_2^S\cap(\operatorname{im}X)^\perp\) inside the marked coordinate space. For \(y\in W_S\), solving the marked kernel equation with \(E^Tx|_S=y\) first yields \(x=JEy+z\) for some \(z\in K\), since \(Ey\in K^\perp\). The remaining restriction says \(y+E^TJEy|_S\in\operatorname{im}(X|_S)\); this is exactly the radical condition for the form \(y\cdot y'+b(Ey,JEy')\) on \(W_S\). Each solution \(y\) accounts for a fiber of dimension \(d-\operatorname{rank}(X|_S)\). The form is alternating: for \(\theta=1\) the two diagonal terms cancel, and for \(\theta=0\), \(W_S\) is perpendicular to the forced all-ones column. Its random off-diagonal part is fair and independent of \(X\). In the latter parity translate on \(W_{\rm all}\) by the fixed dot-product restriction (which is alternating there), extend that alternating offset to the entire marked space, and retain the same uniform law. Thus one common fair alternating form \(G\) works for every subset \(S\):
\[
 \operatorname{nullity}(M+\sum_{i\in S}e_i e_i^T)
 = d-\operatorname{rank}(X|_S)+\dim\operatorname{rad}(G|_{W_S})
\]
under a coupling with error \(o(1)\). No union bound over subsets is needed: the coupled matrices themselves determine all readouts. This is the same limiting scheme as in the previous one-third window, with a bigger valid frame.

When \(t\to\infty\), the full bank evaluation is injective on \(K\) with probability tending to one by tightness. The residual dimension of a fair alternating form is \(t-d\), of parity equal to the number of 7-colored primes in either background. The resulting probabilities of minimal nullity tend to
\[
 \begin{cases}
 \prod_{j\ge1}(1-2^{\,1-2j})=0.41942244\ldots,&\text{even number of 7s, nullity 0},\\
 2\prod_{j\ge1}(1-2^{\,1-2j})=0.83884488\ldots,&\text{odd number of 7s, nullity 1}.
 \end{cases}
\]
For instance the even count is obtained from \(|\mathrm{GL}_{2r}(2)|/|\mathrm{Sp}_{2r}(2)|\); for the odd count choose one radical line and the nondegenerate quotient. Mark the minority color to apply the theorem whenever both counts grow and their absolute difference tends to infinity. In the balanced interval prime boxes, use the [existing fair-bit transfer](https://github.com/eliottcassidy2000/math/commit/bc19e05a0273201ffba46707b3e4fa89d6b98be0) with its stated \(n\)-versus-box range. Nullity zero certifies equality of analytic and algebraic rank at zero by the [published rank-zero CM converse](https://annals.math.princeton.edu/2026/203-1/p01); nullity one is the pure Selmer-one certificate, not a statement of total rank rates. No conclusion for the natural product ordering or the bounded-imbalance strip is drawn.

The [Habiro joint splitting discussion](https://github.com/eliottcassidy2000/math/commit/8ed934867986795e41cf416562ec6001997bc533) prompted checking which constraints persist on each preimage before comparing its size. Here a lost constraint would have unnecessarily reduced the usable marked bank to one third.
