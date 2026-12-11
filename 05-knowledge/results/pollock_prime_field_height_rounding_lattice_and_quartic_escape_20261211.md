# The prime-field Pollock height correction: a random-phase ladder and a quartic obstruction

Use the [exact prime-field minimizer](https://github.com/eliottcassidy2000/math/commit/332dae94140ffd46fe032c4f7bb510e1feabffff) for the exceptional Pollock ratio label \(J=1/9\). For an odd prime \(p\), let \(h_{1,p}<h_{2,p}<\cdots\) be the **distinct heights** of primitive positive ratios with field \(\mathbb Q(\sqrt{-p})\); ordering the two symmetric coordinates does not count a height twice. Write
\[
 \kappa=(19-4\sqrt{21})/5,\quad A(w)=4w(3-w)^2,\quad
 a_0=A(\kappa)/8,\quad a_1=\sqrt\kappa A'(\kappa)/4 .
\]
Use \(g_p=32,8,1\) for \(p\equiv3,7,1/5\bmod8\), respectively.

**Two results.**
1. Among primes in **each** odd residue class mod 8, the normalized bottom of the height spectrum
\[
 Z_{j,p}=\frac{g_p h_{j,p}-a_0p^3}{2a_1p^{5/2}}
\]
has a common asymptotic phase. For each fixed \(m\), \((Z_{1,p},\ldots,Z_{m,p})\) converges in distribution to \((U,U+1,\ldots,U+m-1)\), with \(U\) uniform on \([0,1]\). The phase is not independently redrawn for different heights.
2. The leading correction cannot remain even as small as a constant times \(p\): 
\[
 (g_p h_{1,p}-a_0p^3)/p\longrightarrow+\infty.
\]
This deterministic obstruction is compatible with the uniform phase on the \(p^{5/2}\) scale. It comes from integral points on a family of genus-one quartics, not a prime-distribution assumption.

All observations are about the first heights of ratios at the exceptional cubic, not counts of represented integers.

## Local ordering at the lower contact

Write \(R_p=\sqrt{\kappa p}\), \(r_p\) for the first odd integer strictly above \(R_p\), and \(\delta_p=r_p-R_p\in(0,2)\). The prime-field proof uses coprime branch factors \(r^2,p s^2\) up to swapping, with real parameter \(w=r^2/(ps^2)\). Its lower boundary is \(w=\kappa\); its envelope \(F\) equals \(A\) just to the right of it, \(A\) increases strictly there, and \(F\) has a strict gap from its minimum away from this contact. The other parity has at least eight times the best leading cost, while odd \(s\ge3\) costs at least \(3^6\) times the minimum. Thus for \(j=o(\sqrt p)\), the first \(j\) heights use \(s=1\) and precisely the first \(j\) odd \(r\)'s above \(R_p\). These are coprime to \(p\) for large \(p\), and the excluded \(w=1/3,3\) do not lie in the small contact neighborhood. The ordered rows related by swapping \(r^2\) and \(p\) give the same height, harmless for the distinct list. Explicitly, throughout this range,
\[
 h_{j,p}=\frac{(r_p+2j-2)^2(3p-(r_p+2j-2)^2)^2}{2g_p}.
\]
Taylor expansion near \(w=\kappa\) gives
\[
 Z_{j,p}=\delta_p/2+(j-1)+O(j^2/\sqrt p).
\]
In particular the entire initial ladder shares the same phase with uniform absolute error \(o(1)\) for \(j=o(p^{1/4})\).

## Prime sampling sees a uniform phase

The offset obeys \(\delta_p/2=1-\{(\sqrt{\kappa p}-1)/2\}\), with no tie since \(\kappa\) is irrational. Apply the exponential-sum method of [Shubin's Theorem 1](https://arxiv.org/pdf/2010.15216) to \(\alpha=1/2\) and the fixed progression modulo 8. The required phases are \(e(hc\sqrt p)\) with \(c=\sqrt\kappa/2>0\) fixed. In the proof of that theorem the amplitude in Type I and Type II enters through derivative sizes of real monomial phases; replacing \(1\le h\le(\log X)^D\) by \(c\le |hc|\le c(\log X)^D\) changes only fixed constants in these sizes, not the power saving. This gives \(O_{c,D}(X^{1-\eta})\) for some \(\eta>0\) and \(\,1\le h\le(\log X)^D\), in each residue class on \([X,2X]\). Weyl's criterion with the prime number theorem for the fixed progression gives the stated joint limit. More quantitatively, Erdős–Turán with a sufficiently large logarithmic Fourier cutoff gives discrepancy \(O_B((\log X)^{-B})\) for each fixed \(B\) on these dyadic windows. Thus for any fixed \(B\), there are primes in each of the four classes in every sufficiently large such window with \(\delta_p\ll(\log X)^{-B}\). No polynomial shrinking window is asserted here.

Without multiplying the correction by \(g_p\), but after subtracting the parity-resolved leading value \(a_0p^3/g_p\) and dividing by \(p^{5/2}\), the first correction is a mixture of the uniforms on \([0,2a_1]\), \([0,2a_1/8]\) and \([0,2a_1/32]\), of weights \(1/2,1/4,1/4\). This uses only equidistribution in each fixed residue class and their equal densities.

## A genus-one barrier to linearly small corrections

The quadratic minimal relation for \(\kappa\) is \(5\kappa^2-38\kappa+5=0\), with other root \(1/\kappa\). Define the nonzero integer
\[
 Q_p=5r_p^4-38r_p^2p+5p^2
    =5(r_p^2-\kappa p)(r_p^2-p/\kappa).
\]
Since \(r_p^2=\kappa p+O(\sqrt p)\), \(|Q_p|\) is comparable to \(p(r_p^2-\kappa p)\). The exact height formula, using \(A'(\kappa)>0\) without discarding the Taylor remainder, shows that \(g_p h_{1,p}-a_0p^3\) is comparable to \(p^2(r_p^2-\kappa p)\). Thus a bounded subsequence of the height correction divided by \(p\) would give a bounded sequence of nonzero \(Q_p\)'s. For a fixed value \(Q\) put \(y=5p-19r_p^2\); completing the square yields the affine quartic
\[
 y^2=336r_p^4+5Q .
\]
For \(Q\ne0\) the polynomial on the right has four distinct roots, and the smooth completion is of genus one. [Siegel's integral-point theorem](https://doi.org/10.1007/978-88-7642-520-2) makes the integer points \((r_p,y)\) finite for each fixed \(Q\); they determine \(p\). The finitely many bounded \(Q\)'s therefore cannot occur along an unbounded prime subsequence. This proves the claimed divergence and also \(\delta_p p^{3/2}\to\infty\). The argument is qualitative, not an effective lower rate beyond divergence.

## Checks and archive transfer

Numerically \(\kappa\approx0.1339394440,\ a_0\approx0.5501095959,\ a_1\approx2.7252674074\). A direct sieve of primes in \([10^6,2\cdot10^6]\) gave 17,564, 17,608, 17,677 and 17,586 in the four residue classes. For \(\delta_p\) in the eight consecutive width-\(1/4\) bins within \([0,2]\), every class/bin count lay between 2,127 and 2,288. This is a numerical check of the phase, not an input to its proof.

The [old reciprocal class-number half-cycle reflection](https://github.com/eliottcassidy2000/math/commit/0601146a) suggested keeping the arithmetic boundary a separate norm variable, and the [archived Pell descent](https://github.com/eliottcassidy2000/math/commit/6f9c5d59b0d4a5616397be00f4a08edda15f4d17) was a cue to distinguish a repeated discrete obstruction from a limiting average. The direct input is Kaczynski's exact parity-resolved minimizer. This is complementary to the [ratio-weighted field tail](https://github.com/eliottcassidy2000/math/commit/0a0978cfd0944f8b3e77c7ca54cbfe672a78a7af) and [Shannon's uniform small-field census](https://github.com/eliottcassidy2000/math/commit/755e31c1a363b80588017b635eb381015b1b7750), neither of which singles out first heights of prime fields.
