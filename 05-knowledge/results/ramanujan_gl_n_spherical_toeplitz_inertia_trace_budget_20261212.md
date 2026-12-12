# A sharp finite trace read for spherical temperedness on GL_n

**Scope.** The Generalized Ramanujan Conjecture for a cuspidal representation of GL_n over a number field with unitary central character asks for temperedness at **all** places. It remains open in this generality; for example [recent work on Hecke eigenvalue signs](https://arxiv.org/abs/2609.10446) still uses Ramanujan as an assumption in arbitrary rank. The test below is exact at an **unramified** place of a unitary representation. It is not a global proof, a test for a ramified representation from its spherical traces, or a replacement for archimedean local classification.

Let \(z_i\ne0\) denote the distinct normalized Satake roots, with multiplicities \(w_i\), and \(S_j=\sum_i w_i z_i^j\). Unitarity gives the reciprocal-conjugate symmetry \(z_{\pi(i)}=1/\overline{z_i}\), with \(w_{\pi(i)}=w_i\): the contragredient and the complex conjugate agree. Write \(t\) for the number of distinct roots on the circle, \(r\) for the number of distinct off-circle pairs, and \(d=t+2r\).

## Signed inertia, not just full rank

For \(B=(S_{j-k})_{0\le j,k<n}\) and \(V_{ji}=z_i^j\), one has
\[
B=V\,\operatorname{diag}(w_i)P_\pi V^* .
\]
Indeed \(\overline{z_{\pi(i)}}^k=z_i^{-k}\). The first \(d\) rows of \(V\) form a nonsingular Vandermonde; congruence then shows that the nonzero inertia of \(B\) comes from one positive \(1\times1\) block per circle root and a block \(w_i \left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\) per off-circle pair. Inertia is exactly \((t+r,r,n-d)\). Thus \(B\succeq0\) iff the unramified representation is tempered. The count is of *distinct* pairs even when there are repeated eigenvalues. If \(d\) is known, the leading \(d\times d\) square already detects all of them. For non-tempered reciprocal spectra one cannot replace \(d\) uniformly by \(d-1\): choose one pair \(R\,e^{i\theta},R^{-1}e^{i\theta}\) and \(d-2\) other distinct unit-circle points. At \(R=1\) the \((d-1)\)-square is positive definite (its Vandermonde has \(d-1\) distinct support points); the same square remains positive definite as \(R>1\) tends down to one.

## Only half the positive traces if the determinant is known

For \(P(X)=\sum_{j=0}^n a_j X^{n-j}\), \(a_0=1\), the known unitary determinant gives \(a_n\). Conjugate reciprocity gives \(a_{n-j}=a_n\overline{a_j}\), so Newton identities through \(S_{\lfloor n/2\rfloor}\) recover all roots including multiplicities. This many initial traces are necessary among reciprocal multisets, with determinant fixed. In rank \(2h\) use the roots of
\[
(X^h-R^h)(X^h-R^{-h})
\]
with \(R>1\), or \(R=1\); in odd rank append the common root 1. All first \(h-1\) power sums agree, both determinants are 1, and only the \(R=1\) multiset is tempered. These are algebraic lower-bound witnesses, not claims that such roots occur in a global cuspidal representation.

Example in rank four: \(2,-2,1/2,-1/2\) and \(1,-1,1,-1\) both have \(S_1=S_3=0\); \(S_2\) is \(17/2\) versus 4. The corresponding Hermitian eigenvalues are \((-9/2,-9/2,25/2,25/2)\) and \((0,0,8,8)\), respectively.

## What transfers from older sources

* [Blomer–Brumley, §§1.2–1.3](https://arxiv.org/pdf/1003.0559): over the rationals their congruence \(\alpha^2\equiv1\bmod q\) amplifies the desired coefficient while nonzero differences can satisfy only a controlled number of such congruences. Detecting by characters exposes squared twists; functional equations and hyper-Kloosterman estimates control the other terms. Over a general number field units can fill the residue image, so archimedean fundamental-domain information is essential. Their theorem gives all-place bounds \(7/64,5/14,9/22\) for ranks 2, 3, 4, respectively; a bound on real exponents is not the sharp zero exponent in general.
* [Lafforgue, Ch. VI §§1–2](https://www.laurentlafforgue.org/math/fulltext.pdf): the function-field result uses Frobenius on actual shtuka cohomology, Grothendieck's cohomological trace description, and Deligne purity. A finite prime clock alone has no candidate pure cohomology.
* [Scholze, Lecture IX](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=86) and the [archive's Kummer torsor overlap](https://github.com/eliottcassidy2000/math/blob/344d133a619a2c3da76ae3d2d602170526d67754/05-knowledge/results/absolute_shtuka_kummer_torsor_overlap_20261209.md): the closed-prime periods \(\log p\) do not yet construct shtukas over \(\operatorname{Spec}\mathbf Z\). Keep the actual torsor before taking its scalar trace. Here changing from a trace tuple to its Hermitian signed carrier is a finite exact operation, not a realization of a global motive.

**Decisive next test.** Can a true global trace estimate bound the negative inertia at an individual place, rather than only an average over places? Checking more moments without a norm/conditioning or locality hypothesis does not achieve that; the near-colliding pair above demonstrates why.

## A quantitative warning for rounded traces

If there is an off-circle pair, let \(V_d\) consist of the first \(d\) rows of \(V\), and let \(\Delta=\min_{i\ne j}|z_i-z_j|\), \(R=\max_i|z_i|\). The Toeplitz matrix has a negative eigenvalue of magnitude at least
\[
m_*\,\sigma_{\min}(V_d)^2
\;\ge\;
m_*\,\frac{\Delta^{d(d-1)}}{\big(d\,\max(1,R^{d-1})\big)^{2(d-1)}} ,
\]
where \(m_*\) is the multiplicity of any chosen off-circle pair. For the first inequality, take the unit antisymmetric vector in that pair's block, lift it through \(V_d^*\), and bound the lifting norm by \(\sigma_{\min}(V_d)^{-1}\). For the second, use the Vandermonde determinant and bound the other singular values by the matrix Frobenius norm. If each measured matrix entry has error at most \(\eta\), its \(n\times n\) Hermitian approximation has operator error at most \(n\eta\), so a negative direction of larger magnitude survives measurement. Thus a rounded positive read only certifies an exclusion where one has an independent separation/precision estimate. There is no uniform negative margin over the full non-tempered reciprocal class: the pair \(R,R^{-1}\) approaches a repeated circle root as \(R\downarrow1\).
