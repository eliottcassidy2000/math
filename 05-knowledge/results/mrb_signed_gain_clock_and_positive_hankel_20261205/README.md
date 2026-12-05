# Two MRB gains: a zero strip and a sharper Schur reconstruction

## Source ledger

- Burns's [integrated analogue notebook](https://oeis.org/A037077/a037077_6.pdf) distinguishes the discrete alternating functional from a continuous contour integral. The [rationality preprint](https://www.academia.edu/144590997/On_the_Rationality_or_Transcendentality_of_the_MRB_Constant) treats the same distinction through Abel regularization.
- [Analytic structure and reciprocal residues](https://www.academia.edu/171694177/The_Analytic_Structure_of_the_MRB_Constant_Abel_Plana_Summation_Reciprocal_Residues_and_a_Universal_Greedy_Expansion) and [greedy residue with geometry](https://www.academia.edu/175280204/A_Convergent_Greedy_Residue_with_Geometry_Ramanujan_and_Michele_Nardellis_Version) distinguish the modular identity for the eighth residue from the unproved arithmetic of the gap to MRB. Nonzero rational targets also have nonterminating greedy expansions.
- The revised [Lebsir/square-interval manuscript](https://www.academia.edu/180816586/What_Lebsirs_Prime_Progressions_Gave_the_MRB_Problem_Square_Interval_Symmetry_Pronic_Centers_and_Euler_Polynomial_Corrections) displays the corrected centered sign \((-1)^d\) and Euler-polynomial curvature expansion. Compare the [prior MRB–Leech synthesis and audit](https://github.com/eliottcassidy2000/math/commit/1cc7db41cdda5e38f16412f8fbd3dc988b6bf12d), which also separates formal CM conjugacy from legal tournament moves.
- [Finite partial-sum irrationality](https://www.journals.latticescipub.com/index.php/ijam/article/view/1307) is not irrationality of the limit. [83 Ways](https://www.academia.edu/179938230/83_Ways_Not_to_Prove_the_Rationality_of_the_MRB_Constant_An_invitation_to_find_a_way_that_works) gives a positive discrete moment model and explicitly asks for arithmetic coefficients, not just determinant decay. Our Section 2 improves its analytic reconstruction estimate on that exact measure. The author-site geometry and Crandall PDFs were not directly accessible in this pass; the [recovered-source repository](https://github.com/eliottcassidy2000/math/commit/1cc7db41cdda5e38f16412f8fbd3dc988b6bf12d) documents the supplied geometry reading. The search did not recover the direct private uploads.

## 1. A signed gain distribution proves an exact zero strip

Let \(u_n=\log(n)/n\), \(a=u_2=u_4\), and \(b=u_3>a\). The gain deformation of MRB is
\[
M(z)=\sum_{n\ge2}(-1)^n(e^{zu_n}-1),\qquad M(1)=C_{\rm MRB}.
\]
After the first term keep the adjacent pairs \((3,4),(5,6),\ldots\) in order. Since \(u_n\) strictly decreases for \(n\ge3\), their disjoint integration intervals give an identity of entire functions:
\[
M(z)/z=\int e^{zu}\,d\nu(u),\quad
d\nu=\left(1_{[0,a]}-\sum_{k\ge2}1_{[u_{2k},u_{2k-1}]}\right)du .
\]
The quotient at zero is interpreted by continuity. Pairing converges locally uniformly by boundedness of \(ze^{zu}\) on bounded \(z\) sets and summability of the disjoint interval lengths. The sign is nonnegative below \(a\), negative on \((a,b)\), and nonzero on positive-measure sets on both sides. Multiplying by \(e^{-az}\) recenters at the sign change. The real derivative of the resulting transform is strictly negative for every real \(z\). For \(0<\operatorname{Im}z<\pi/a\) its imaginary part is strictly negative: \(\sin((\operatorname{Im}z)(u-a))\) has the sign of \(u-a\) throughout the support, and \(b-a<a\). The conjugate statement holds below the axis.

Thus the only zeros in \(|\operatorname{Im}z|<2\pi/\log 2\) are 0 and one simple positive real zero in \((25,26)\). The zero at 0 is simple since \(M'(0)\ge2a-b-u_5>0\), equivalent to \(2^{15}>3^5 5^3\). The bracket follows from the alternating bounds ending at 20 and 21; the following integer certificates enclose \(M(t)\) in units \(10^{-12}\):
- \(t=25\): \([84124382149096,120627777571721]\).
- \(t=26\): \([-95425353932887,-53070930741711]\).

To reproduce, for \(n=2,\ldots,21\) bisect integers \(q\) in \([0,10^{17}]\) to find the greatest \(q\) with \(q^n\le10^{12n}n^t\). Use \([q,q+1]\) for the scaled radical, subtract \(10^{12}\), and use the lower and upper interval endpoints respecting each sign. \(M(1)\) is not asserted algebraic, irrational, or equal to a modular residue. This strip theorem concerns the deformation.

## 2. Spend the degree budget twice on exactly Burns's positive measure

The 83 Ways measure has atoms \(1/k\) for \(k\ge2\), weight \(v_2=2\sqrt2-3^{1/3}-5^{1/5}>0\), and \(v_k=(2k)^{1/(2k)}-(2k+1)^{1/(2k+1)}\asymp(\log k)/k^2\) for \(k\ge3\). Its total mass is MRB. Its dimension-\(h\) Schur reconstruction error is
\[
E_h=\min_{\deg P<h,\ P(0)=1}\sum_{k\ge2}v_k P(1/k)^2 .
\]
The paper tests a polynomial that vanishes at the first \(h-1\) atoms and obtains \(O(\log h/h^2)\). Split the budget instead. Use \(\ell=\lfloor(h-1)/2\rfloor\) zeros at \(k=2,\ldots,\ell+1\). Their product \(\prod_{r=2}^{\ell+1}(1-r x)\) lies in \([0,1]\) on the remaining atoms. Spend the remaining \(m=h-1-\ell\) degrees on the Fejér polynomial
\[
Q_m(y)=\left(\frac{\sin((m+1)\theta/2)}{(m+1)\sin(\theta/2)}\right)^2,\qquad \cos\theta=1-2y .
\]
It is a polynomial of degree \(m\) in \(y\), has value 1 at 0, and on \([0,1]\) lies between 0 and \(\min(1,1/((m+1)^2 y))\). Substitute \(y=(\ell+1)x\). With \(T=(\ell+1)(m+1)^2\asymp h^3\), split the remaining sum at \(k=T\). Below \(T\), the square of the bound is at most \(k^2/T^2\); above it use 1. Hence
\[
0<E_h\ll (\log h)/h^3 .
\]
This is an analytic improvement, **not** an improvement in arithmetic of the coefficients. The exact MRB constant needs no tail in its defining positive measure, but the higher moments still contain genuinely infinite radical sums. In contrast, the [perfect-28 zeta-seven kernel](https://github.com/eliottcassidy2000/math/commit/6b1f11313491798cdb8e62eeeb2ad66faf92a6dc) has higher moments in a single affine rational pencil.

## 3. Why an even faster determinant alone would not prove anything arithmetic

For any fixed \(\beta>0\), keep the same MRB weights and merely put them at \(k^{-\beta}\). Their total mass is unchanged. The size-\(h\) Hankel determinant then satisfies
\[
\log D_h^{(\beta)}=-\beta h^2\log h+O_\beta(h^2).
\]
Upper bound: for ordered indices \(k_i\ge i+1\), bound each gap by \(i^{-\beta}\) and sum the weight products using total mass. Lower bound: use only the first \(h\) atoms; their gaps are at least \(\beta(j-i)/(h+1)^{\beta+1}\) and their weights have a polynomial lower bound. The Vandermonde product gives the matching leading term. This puts the paper's MRB exponent \(\beta=1\) and our [octavian norm exponent \(\beta=2\)](https://github.com/eliottcassidy2000/math/commit/f936235f2674ba3a1c0ed092168bd72f8eea2aa7) under one theorem. An arbitrarily large leading exponent is available by relabeling the geometry, even for positive rational weights of polynomial size having rational total mass, e.g. \(1/[k(k-1)]\) for \(k\ge2\). So the priority is the arithmetic normalization, not maximizing determinant decay by itself. This is the analytic analogue of the prior [tournament pressure obstruction](https://github.com/eliottcassidy2000/math/commit/7fb27e5e4b9392cce8063bcdcffffb55a5270eeb): controlling a local signal does not automatically control the quantity ultimately read out.
