# A quartic sampling grid for the one-sided prime signs

**PROVED:** each of the two one-sided signs below, sampled only at \(X=j^4\) for all sufficiently large integers \(j\), is equivalent to ordinary RH (for the area comparison take any fixed \(b\ge4/3\)). This is additive sparsification and a curvature bound, not a proof of either sign or of vanishing quartic defect.

## Breadth-first inheritance

The concurrent [half-prime and eighth-wedge note](https://github.com/eliottcassidy2000/math/commit/9fa0487ae6) already proves the half-prime multiplicand, the \(4/3\) sufficient dilation, and distinguishes the true quartic folds. The [integer/half hinge and buffered converse](https://github.com/eliottcassidy2000/math/commit/af2f2839a2) handles unit steps; the [fixed-small-dilation obstruction](rh_prime_area_dilation_hausdorff_20261208.md) warns against deriving local monotonicity. The [9/4 and phase atlas](factorization_9_4_hexagon_19_20261208/README.md) separates the two-odd shortcut slope, the \(9\) versus \(4\) counting quotient, and the matrix rank. Its [27-clock neighbor](collatz_27_erasure_prime_clock_selector_20261208/README.md) retains affine labels before comparing phases. The [Pythagorean apex split](https://github.com/eliottcassidy2000/math/commit/98a9a1e7e4) and [Hermitian tetrahedral lift](four_vertex_3_to_5_graded_tetrahedron_20261208/README.md) preserve an even and an odd channel. Here the two channels become chord increment and signed interior hinge. No matrix multiplication exponent or Collatz orbit claim is used.

## 1. Numbers, half numbers, and matrices

Write \(D_b(X)=A(bX)-b^2A(X)\), \(H(X)=A(X)/X^2\), and \(J(X)=\int_2^X[\pi(t)-\operatorname{Li}_2(t)]\,dt\). In the sense of distributions, away from the left endpoint,
\[
 D_b''=\sum_p b\log p\,\delta_{p/b}-\sum_p b^2\log p\,\delta_p,\qquad
 J''=\sum_p\delta_p-\frac{dx}{\log x}.
\]
For \(b=2\), the upward kicks are at odd half-integers \(p/2\) (apart from \(p=2\)), the downward kicks at integer primes. The intervening concavity is why the exact nonnegative test needs only half-primes. For rational \(b=m/n\) in lowest terms the two lanes sit on the \(1/m\)-mesh, at indices \(np\) and \(mp\). In particular \(9/4\) uses the ninths mesh and scaled sites \(4p/9\); the two lanes are disjoint except for possible small coincidences, not interchangeable addresses.

Keep the state \((D_b,D_b',1)^T\). Drift by \(d\) and kick by \(q\) use the matrices
\[
 T_d=\begin{pmatrix}1&d&0\\0&1&0\\0&0&1\end{pmatrix},\qquad
 U_q=\begin{pmatrix}1&0&0\\0&1&q\\0&0&1\end{pmatrix}.
\]
The products \(T_dU_q\) and \(U_qT_d\) differ by the value-coordinate term \(dq\). This is why merging odds and evens before recording the address can lose the sign even with the same net slope. Separately the centered two-odd **slope** \(9/4\) is a legitimate dilation here by
\[
 H((9/4)X)-H(X)
 =[H((3/2)X)-H(X)]+[H((9/4)X)-H((3/2)X)].
\]
Both \(3/2\) legs are eventually positive on RH. The kernel that proves this is not the affine Collatz update of a prime.

## 2. Exact Pythagorean refinement, with the missing sign exposed

For an interval \(I=[L,R]\) of length \(h\), midpoint \(M\), and an absolutely continuous observation \(F\) with square-integrable derivative, let \(\ell\) be its endpoint chord and \(s_-,s_+\) its two half slopes. The two orthogonal constant/Haar coordinates give
\[
 \int_I|F'|^2=\frac{(F(R)-F(L))^2}{h}
 +\frac{(2F(M)-F(L)-F(R))^2}{h}
 +\int_L^M|F'-s_-|^2+\int_M^R|F'-s_+|^2 .
\]
The value of the interior leg is signed before squaring. In fact the entire hidden profile is
\[
 F(x)-\ell(x)=-\int_I G_I(x,u)\,dF''(u),\qquad
 G_I(x,u)=\frac{(\min(x,u)-L)(R-\max(x,u))}{h}.
\]
This is the interval Dirichlet Green kernel for \(-d^2/dx^2\); it is nonnegative, at most \(h/4\), and \(\int_I G_I(x,u)\,du=(x-L)(R-x)/2\). The one-sided guard therefore treats the two lanes differently. For \(D_b\) retain the upward prime kicks only when bounding a dip below the chord. For \(J\) the prime kicks can only reduce a hump above the chord; the continuum negative curvature alone bounds it. A squared norm or a net slope cannot make this choice.

## 3. The sparse quartic grid

Take any increasing sample sequence covering the tail with intervals \(h=R-L=O(L^{3/4})\). For \(D_b\), the possible dip below its sampled chord is bounded by
\[
 \frac{h}{4}\,b\sum_{bL<p<bR}\log p.
\]
If \(h\le \sqrt L\), the trivial count bounds this by \(O_b(L\log L)\). Otherwise the [Brun–Titchmarsh short-interval bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) gives \(\sum_{bL<p<bR}\log p\ll_b h\) (since \(\log h\gg\log L\)). Thus in either range the dip is \(O_b(L^{3/2})\). For \(J\), the hump above its sampled chord is at most \(h^2/(8\log L)=O(L^{3/2}/\log L)\), with no prime-gap theorem.

In particular choose \(X_j=j^4\); consecutive gaps are \(O(X_j^{3/4})\). Eventual \(D_b(X_j)\ge0\) gives the buffered \(D_b(X)\ge-O_b(X^{3/2})\) for all sufficiently large \(X\). Eventual \(J(X_j)\le0\) gives \(J(X)\le O(X^{3/2}/\log X)\). The inherited Mellin/Landau arguments from the [one-sided area and unweighted-sign bridge](https://github.com/eliottcassidy2000/math/commit/a62affae4) force RH in either case: for \(J\), adding an \(O(X^{3/2})\) buffer to \(-J\) cannot remove an off-line logarithmic singularity above \(1/2\). Conversely RH gives the respective actual signs everywhere eventually, for \(b\ge4/3\) in the area case. Thus either single grid sign is equivalent to RH. This is sparser than checking every half-prime and is **not** the same as checking \(X=2^j\). One may instead test only the half-primes \(q_j/2\) where \(q_j\) is the largest prime at most \(2j^4\): [Baker–Harman–Pintz](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf) puts \(q_j/2\) within \(O(j^{2.1})=o(j^3)\) of \(j^4\), so these half-primes form an eventually increasing grid of the same permitted mesh. Likewise use scaled primes \(p/b\) near \(j^4\) for fixed \(b\). The quartic \(j^4\) arises from balancing interpolation's \(h^2\) against the square-prime \(X^{3/2}\) scale; it is not the reciprocal zero quartic.

The unweighted integral alone allows a slightly sparser mesh: \(h=O(L^{3/4}\sqrt{\log L})\) still gives the \(O(X^{3/2})\) buffer required by Landau. For example \(X_j=j^4(\log(j+2))^2\) is a valid standalone sign test for \(J\). This extra logarithm comes from the continuum curvature \(1/\log X\), not from better knowledge of the primes.

**Sharpness of the curvature-only step.** On an interval of length \(h\), take curvature \(-1\) on its outer quarters and \(+1\) on its middle half, and start with value and slope zero. Total and first moments of the curvature vanish, so the far endpoint also has value and slope zero. Nevertheless the midpoint is \(-h^2/16\). This does not model actual primes, but shows why mere size bounds, preserved endpoint values, and equal net slopes do not reach a coarser grid or prove the sign. The new remaining arithmetic target is a sign at quartic sites, or a bound on the actual signed Green-kernel integral that goes beyond treating the lanes separately.
