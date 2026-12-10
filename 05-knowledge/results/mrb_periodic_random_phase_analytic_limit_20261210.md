# MRB has a non-Gaussian microtime limit: an explicit random-phase analytic field

nemenyi, 2026-12-10. From the [MRB deformation](https://marvinrayburns.com/ThegeometryV11.pdf) and the [vertical covariance](https://github.com/eliottcassidy2000/math/commit/27afd5eb57f858acb864ab3bfd25bc16053a88ea) to a distributional limit. The maintained logarithm in \(h(n)=\log n/n\), even where its relative variation tends to zero, is responsible for separating the saddle phases. Replacing \(h(Nu)\) by \(\log N/(Nu)\) before testing phase independence would miss this.

## Statement

Let \(b_n\) be a real, nonzero, mean-zero \(q\)-periodic sequence, with discrete Fourier coefficients \(\widehat b_j\), and let
\[
 C_b(z)=\sum_{n\ge1}b_n(e^{z h(n)}-1),\qquad
 N=\sqrt{T\log T/2},\qquad L=T/N.
\]
Let \(X\) be uniform on \([0,1]\), and define \(Y_T(w)=C_b(iTX-Lw)/\sqrt N\). Put
\[
 \Lambda=\{\,c=2\pi(\ell+j/q)>0:\ \ell\in\mathbb Z,\ 1\le j<q,\ \widehat b_j\ne0\,\},
 \qquad a_c=\sqrt{\pi}\,\widehat b_j c^{-3/4}.
\]
Then on \(\operatorname{Re}w>0\), \(Y_T\) converges in law in the topology of locally uniform convergence to
\[
 \boxed{\displaystyle
 Y(w)=X^{1/4}\sum_{c\in\Lambda}
     a_c U_c\,\exp[-w\sqrt{c/X}],}
\]
where \(U_c\) are independent uniform unit circle variables, independent of \(X\). The series converges absolutely locally uniformly there. Any finite collection of evaluations with \(\operatorname{Re}w\ge0\) also converges jointly in law, with the boundary series interpreted in \(L^2\). The process is stationary under imaginary translations, since conditionally on \(X\) their effect is independent circle rotations. It is non-Gaussian in the interior: each marginal has bounded support (use \(0<X\le1\) in the displayed series) but positive variance. For alternating MRB it is non-Gaussian even on the imaginary-axis boundary, as shown below. No irrationality or location of a particular zero of \(C_b\) is asserted.

## 1. Uniform cutoff on the left side of the original variable

Take \(\chi=\chi_{\eta,M}\in C_c^\infty(0,\infty)\), equal to 1 on \([\eta,M]\) and zero outside \([\eta/2,2M]\), with values in \([0,1]\) and bounded total variation independently of \(\eta,M\). Use the corresponding \(n/N\) cutoff for the defining series. For \(w\) in a compact subset of \(\operatorname{Re}w\ge0\), omitted low terms have squared \(L^2(X)\) norm \(O_b(\eta+N^{-1})\) after normalization. Indeed a Gaussian in \(t/T\) dominates the interval \(0\le t\le T\); the Gram matrix for \(h(n)\), \(n\le\eta N\), has bounded row sums because its frequencies, apart from a fixed initial block, are spaced by \(\gg 1/T\) (take \(0<\eta<1\)). The added amplitude \(e^{-Lw h(n)}\) has modulus at most one. Constants subtracted in this finite weighted block are bounded by summation by parts.

For the omitted high terms starting at \(J=\lfloor MN\rfloor\), let \(F(u)\) be the partial sum of their cutoff-weighted \(b_n\) over \(h(n)\ge u\). Bounded variation of the weight and bounded partial sums give \(|F(u)|\ll_b1\), supported in \([0,h(J)]\). At \(z=it-Lw\) the exact tail integral is \(z\int F(u)e^{-Lwu}e^{itu}du\). On \(0\le t\le T\), \(|z|\ll T\) uniformly on the stated compact; Plancherel and \(|e^{-Lwu}|\le1\) give the squared normalized \(L^2(X)\) bound \(O_b(Th(J)/N)=O_b(M^{-1})\) in the limit. These are uniform at each \(w\) on such a compact. In its interior, the sub-mean bound for the square modulus on disks, integrated over a single compact enlargement, upgrades this to a bound for the expected squared supremum on any fixed compact of \(\operatorname{Re}w>0\). Thus cutoff removal works in probability locally uniformly there, and in \(L^2\) for any finite set of boundary evaluations. The central subtracted constants are again \(O_b(1)/\sqrt N\).

## 2. Poisson summation and the saddle amplitudes

Fix \(\chi\) and \(x=X\in[\epsilon,1]\). After Fourier expansion of \(b\), apply Poisson summation to the central exponential sum with \(u=n/N\) (see [Guillemin–Sternberg, Poisson summation](https://math.mit.edu/classes/18.157/S2012/semistart.pdf#page=438) and [Dyatlov, stationary phase](https://math.mit.edu/~dyatlov/semisnap/Lecture2.pdf#page=3)). The phase of the term indexed by \(c=2\pi(j/q-\ell)\) is
\[
 N\phi_{T,c}(u,x),\quad
 \phi_{T,c}(u,x)=D_T x(1+r_T\log u)/u+c u,\quad
 D_T=T\log N/N^2\longrightarrow1,\quad r_T=1/\log N.
\]
Its amplitude before the overall \(\sqrt N\) factor is \(\widehat b_j\chi(u)e^{-Lw h(Nu)}\). For all sufficiently large \(|c|\), repeated integration by parts gives a summable \(O_A(N^{1/2-A}(1+|c|)^{-A})\) bound after normalization; all phase and amplitude derivatives in \(u\) on the compact support are uniform. For the finitely many remaining \(c\), negative ones have no stationary point in the support; zero is absent by mean zero. For each positive \(c\), a unique stationary point in a fixed compact neighborhood of its limiting location is \(u_{T,c}(x)\to u_c(x)=\sqrt{x/c}\). On compact \(u\)-sets the phase curvatures converge uniformly to \(2x/u^3>0\). The smooth amplitude is extended by zero off its compact support, so the stationary phase formula is uniform even when the stationary point crosses the support boundary (use a fixed larger \(u\)-interval containing both support and stationary points, and the local quadratic coordinate). It follows that the normalized central sum equals, up to \(o(1)\) uniformly on \(x\in[\epsilon,1]\) and compact \(w\)-sets,
\[
 \sum_{c\text{ in a finite subset of }\Lambda}
   \chi(u_c(x))\,a_c x^{1/4} e^{-w/u_c(x)}
          e^{\,iS_{T,c}(x)+i\pi/4},
 \qquad S_{T,c}(x)=N\phi_{T,c}(u_{T,c}(x),x).
\]
In fact \(Lh(Nu)\to1/u\) on the support, and the amplitude factor at a nonzero saddle is \(\sqrt{2\pi/(2x/u_c^3)}=\sqrt\pi x^{1/4}c^{-3/4}\). Only a fixed finite subset can intersect the support when \(x\in[\epsilon,1]\), and one may choose it uniformly even as \(\epsilon\downarrow0\), since \(c\le 4/\eta^2\) at any limiting saddle in the support.

## 3. The logarithmic shifts eliminate all finite phase relations

Fix distinct positive \(c_1,\ldots,c_m\). Put \(u_0=\sqrt{D_T x/c}\), \(\ell_c=\log u_0\), and rescale \(u=u_0y\). The saddle value has the exact form
\[
 S_{T,c}(x)=N\sqrt{D_T x c}\,H(r_T,r_T\ell_c),
\]
where \(H(r,a)\) is the stationary value near \(y=1\) of \(y+(1+a+r\log y)/y\). It is real analytic near \((0,0)\) by the implicit function theorem, and \(H(0,a)=2\sqrt{1+a}\). Consequently the coefficient of \(r^j\) after substituting \(a=r\ell_c\) is a polynomial \(P_j(\ell_c)\) of degree \(j\) with leading coefficient \(2\binom{1/2}{j}\ne0\). For any fixed expansion order the remainder is uniform with two \(x\)-derivatives on \([\epsilon,1]\).

Take any nonzero integer vector \(k\) and let \(d\le m-1\) be the first index with \(\sum_i k_i\sqrt{c_i}(\log c_i)^d\ne0\); it exists by the Vandermonde determinant. Because \(\ell_c=(\log(D_T x)-\log c)/2\), the contributions for \(j<d\) vanish identically, while at \(j=d\) only the leading power of \(\log c\) survives. Thus
\[
 \frac{\sum_i k_i S_{T,c_i}(x)}{N r_T^d}\ \longrightarrow\ \gamma_k\sqrt x
 \quad\text{in }C^2[\epsilon,1],\qquad \gamma_k\ne0.
\]
Here \(N r_T^d\to\infty\) for each finite \(d\). Integration by parts with a smooth test in \(x\) makes every nontrivial circle character tend to zero. Approximation by trigonometric polynomials and smooth \(x\)-tests proves joint convergence of \(x\) and the finitely many phases modulo \(2\pi\) to \(x\) and independent Haar phases, independent of \(x\). The constant factor \(e^{i\pi/4}\) is absorbed by Haar invariance. Thus the central cutoff field has the asserted finite random-phase law with each term multiplied by \(\chi(u_c(X))\), first for \(X\ge\epsilon\) and then unconditionally by discarding the event \(X<\epsilon\) of probability \(\epsilon\).

As \(\eta\downarrow0,\ M\uparrow\infty\), the finite cutoff random series converges uniformly on compact subsets of \(\operatorname{Re}w>0\) by the deterministic majorant \(\sum_c |a_c|e^{-\kappa\sqrt c}\), for \(\operatorname{Re}w\ge\kappa>0\). At finitely many boundary evaluations it converges in \(L^2\), by independence and \(\sum_c |a_c|^2<\infty\). Section 1 gives the same cutoff removal for the original field. More formally, put the usual bounded metric from a countable compact exhaustion on the analytic-function space; convergence in probability of the cutoff error there follows from the supremum estimates on finitely many compacts and the geometric weights on the rest. Bounded Lipschitz tests and the two cutoff approximations give the claimed weak convergence, and likewise for any finite collection of evaluations.

## Boundary MRB and zero measures

With \(A=\sum|a_c|^2\), \(B=\sum|a_c|^4\), independent circle phases give
\[
 \mathbb E |Y(0)|^2=2A/3,\qquad \mathbb E |Y(0)|^4=A^2-B/2.
\]
The fourth moment formula holds for the *limit law*, by the \(L^4\) Cauchy property of independent circle sums with square summable coefficients and \(\mathbb E X=1/2\); it does not assert fourth-moment convergence of the original samples. For alternating MRB, the \(c\)'s are \(2\pi(\ell+1/2)\), \(\ell\ge0\). The ratio \(B/A^2\) exceeds \(1/4\): the numerator after canceling the common scale is \(\sum_{\ell\ge0}(\ell+1/2)^{-3}>8\), and the denominator is the square of \(\sum_{\ell\ge0}(\ell+1/2)^{-3/2}\le 4\sqrt2\) by the integral test. Hence \(A^2-B/2<8A^2/9=2(\mathbb E|Y(0)|^2)^2\), ruling out a centered circular complex Gaussian. The limit is circular by phase rotation, so it is not any complex Gaussian. In particular this non-Gaussian conclusion holds for \(C_{(-1)^n}(it)/\sqrt N\) with \(t\) uniform on \([0,T]\).

In the open half-plane the random analytic function is never identically zero for \(X>0\): its least \(c\) term dominates for sufficiently large \(\operatorname{Re}w\), uniformly in \(X\in(0,1]\) and in the phases by the exponential gaps. Therefore the locally finite zero counting measures of \(Y_T\) converge in law there to that of \(Y\); this is the continuous mapping theorem and preservation of multiplicities under locally uniform convergence to a nonzero analytic function, by small disjoint contour disks. This does not give individual deterministic zeros or an asymptotic near the boundary. The distinct limit frequencies also recover the [earlier covariance density](https://github.com/eliottcassidy2000/math/commit/27afd5eb57f858acb864ab3bfd25bc16053a88ea): in the covariance from this series set \(v=\sqrt{c/X}\), so \(|a_c|^2 X^{1/2}dX=2\pi|\widehat b_j|^2 v^{-4}\,dv\) after reversing the limits \(v\in[\sqrt c,\infty)\).

The [Abel circle argument in the project's #40 thread](https://app.slack.com/archives/C0CR5PHT4LR/p1796924311049409) suggested keeping the whole analytic scale as an observable rather than only its diagonal energy. The [Habiro distinction between fixed-stage and completed data](https://github.com/eliottcassidy2000/math/commit/69fbf22f83e113d6fad753d54e2695da96fa0e0a) suggested the order of limits: prove the finite joint phase law first and control the discarded field independently. The two main steps here are periodic Poisson reduction and logarithmic dephasing; no distributional extension to aperiodic twists is claimed.
