# Octal square cycles, the p²qr balance, and a four-tap prime filter

**Status.** Exact finite-cycle and divisor connections; a new three-family prime-area signed filter that is equivalent to RH. Its positive margin follows from the [independently checked RH theorem](https://math.mit.edu/~drew/shortgrh/). No independent proof of the prime cancellation is asserted.

## 1. Recover the nine labels without dropping a fixed point

For \(S_8(n)\), the sum of squares of the octal digits, the positive cycles in **octal notation** are
\[
(1),\ (24),\ (64),\ (4,20),\ (15,32),\ (5,31,12).
\]
There are **ten** positive periodic labels, or nine if the distinguished fixed point \(1\) is excluded. The extra fixed point \(64_8\) is genuine: \(6^2+4^2=52=64_8\). Decimal has nine positive periodic labels but their periods are 1 and 8, not 1, 2 and 3. The octal split is **three fixed plus seven nonfixed**. Indeed for four or more digits the bound \(49d<8^{d-1}\) gives strict descent, and all remaining inputs map into \([0,147]\) in decimal. A finite scan on this closed interval finds no other cycles; [the replay](octal_square_filter_replay_20261209.py) verifies all positive starts there and the full cycle inventory. The cycle labels should not be confused with basin sizes.

The split meets the old [\(F=U+S\) divisor ledger](collatz_mod6_20260917_divisor_balance_family.md) exactly at the level of counts: for \(N=p^2qr\) with distinct primes, the ten proper nonunit divisors split as seven squarefree and three nonsquarefree. The [tagged lift](trijection_reset_20261020/arithmetic.md) sends each prime label \(\ell\in\{p,q,r\}\) to \(p\,\mathrm{lcm}(p,\ell)\), hitting exactly \(\{p^2,p^2q,p^2r\}\); the prime labels themselves are already in the squarefree seven. This transport has a genuine weighted extension. For real \(s>0\), the unweighted equality becomes a strict drop on the three matched pairs:
\[
\sum_{\ell\in\{p,q,r\}}\left(\ell^{-s}-[p\operatorname{lcm}(p,\ell)]^{-s}\right)
=(1-p^{-s})\big[p^{-s}+(1+p^{-s})(q^{-s}+r^{-s})\big]>0 .
\]
Only the three excess labels need transporting; the seven common ones need no move.

The matching counts do **not** identify the cycle dynamics with a Fano symmetry. If the seven nonfixed octal labels were the points of a Fano plane with the digit-square return preserving its lines, the action would have type \((2,2,3)\), hence order 6. But in \(\mathrm{GL}_3(\mathbb F_2)\), the centralizer of an element of order 3 is \(\mathbb F_4^\times\): preserve its fixed line and irreducible two-plane, and commute with the field action on the plane. It has no involution, so no element of order 6 exists. This supplies a hard obstruction to transporting the seven-label Fano interpretation from the divisor ledger. Also, the [older all-base basin theorem](all_base_digit_powers_modular_mixing_and_basins_20261208.md) gives \(G(8,2)=1\): each of these six basins meets every integer arithmetic progression infinitely often. A residue chart alone cannot separate them. That theorem does not assert that every basin meets every progression in primes.

## 2. A literal 2-by-2 filter with three outgoing prime families

Take multiplicative shift scales \(1,4,16,64\), in the product grid of axes \(4\) and \(16\). Let \(T A(X)=A(4X)\) and
\[
P(Y)=(Y-1)(Y-4)(Y-16),\qquad
B(X)=P(T)A(X)=A(64X)-21A(16X)+84A(4X)-64A(X).
\]
The entry matrix, with columns indexed by the \(4\)-shift and rows by the \(16\)-shift, is \(\begin{pmatrix}-64&84\\-21&1\end{pmatrix}\); it is not rank one. Among four taps at these scales, the weights are uniquely determined up to a scalar by annihilating \(1,X,X^2\). This is the degree-two Vandermonde nullspace, not an assumption of independent axes. The first two annihilations cancel the old linear ramps prime by prime, while the third removes the density main term. The three surviving families, for one prime \(p\) with its \(\log p\) factored out, are:
\[
K_X(p)=
\begin{cases}
0,&p\le X,\\
64(X-p),&X<p\le4X,\\
20p-272X,&4X<p\le16X,\\
64X-p,&16X<p\le64X,\\
0,&p>64X .
\end{cases}
\]
There is one internal sign cut at \(p=68X/5\), but the negative and positive masses still have scale-dependent weights. Equivalently, integration by parts gives an exact signed comparison of three equal-width **logarithmic** bands:
\[
B(X)=64\int_X^{4X}\theta(u)\,du
     -20\int_{4X}^{16X}\theta(u)\,du
     +\int_{16X}^{64X}\theta(u)\,du .
\]
The same comparison with \(\theta(u)\) replaced by \(u\) vanishes.

As a function of \(X\), each prime induces positive jumps of the slope at \(p/64,p/4\) and negative jumps at \(p/16,p\). Between consecutive positive knots, \(B\) is concave. Thus it suffices to check **both** families \(p/64,p/4\) for all sufficiently large primes, not all real arguments, and not just one of the two families. This two-family pattern is forced for four taps that annihilate degrees \(0,1,2\): at ordered scales \(s_0<s_1<s_2<s_3\) the unique null vector is proportional to \(1/\prod_{j\ne i}(s_i-s_j)\), with alternating signs. Accidental coincident prime knots are allowed, but they do not occur here for distinct primes when the scale ratio is a nontrivial power of 4.

## 3. A genuine square-root margin and exact converse

In the integrated explicit formula from the [prime-area note](rh_prime_area_mobius_quartic_20261208.md), the prime-square term is \(-\tfrac23X^{3/2}\). The multiplier on its scale is **\(4^{3/2}=8\)**, a genuine shared scale with the octal lane, and \(P(8)=-224\). The offset gives \(448/3\) in \(B(X)/X^{3/2}\). Under RH the absolute coefficient budget for all nontrivial zeros is at most
\[
(8+1)(8+4)(8+16)(2+\gamma_{\rm E}-\log(4\pi))
=2592(2+\gamma_{\rm E}-\log(4\pi)).
\]
Thus
\[
\liminf_{X\to\infty}\frac{B(X)}{2592 X^{3/2}}\ \ge\
  \frac{14}{243}-(2+\gamma_{\rm E}-\log(4\pi))
  =0.01142175\ldots .
\]
In particular \(B(X)/(2592 X)>0.0114\sqrt X\) eventually using the known Dirichlet theorem. This is a different filter and normalization from the [tilted smoothing at width \(4/3\)](rh_prime_area_smoothed_hinges_94_defect_20261208.md), whose coefficient is about \(0.00345228\). Neither number is a residue or divisor count. All four scales are fixed, so the \(o(X^{3/2})\) remainders in the integrated formula remain of that order after this filter.

Conversely the Mellin multiplier on the prime log-derivative row is \(P(4^{s+1})\); its zeros satisfy \(\Re s=-1,0,1\), and hence it removes the real pole at 1 but cannot remove an off-line zero in \(1/2<\Re s<1\). The [one-sided Landau argument](rh_prime_area_mobius_quartic_20261208.md#1-doubling-really-is-equivalent-to-rh) proves RH from eventual \(B(X)\ge0\), from the two prime-knot families alone, or even from \(B(X)\ge-C_0 X^{3/2}\) for any fixed \(C_0\) (add \(C_0 X^{3/2}\), whose Mellin pole is on the boundary). Thus it implies the [vanishing quartic-defect criterion](rh_nine_fourths_sparse_hankel_prime_knots_20261208.md#1-a-pythagorean-wedge-and-its-trace-square-test) with no unobserved high-frequency gap in the filter.

The remaining direct arithmetic target is the weighted comparison in §2, for the two specified prime-knot families. Odd-support convexity and the three exact annihilations do not suffice: the [positive odd-only model](rh_nine_fourths_sparse_hankel_prime_knots_20261208.md#3-the-43-threshold-works-uniformly-with-exact-rational-knots) with exponent \(1/2<\beta<1\) gives a residual of order \(X^{1+\beta}\) with both signs, since \(P(4^{1+\beta+i\tau})\ne0\). Even the square-root **lower bound** therefore requires true information about prime weights. A finite octal or divisor transport certifies why the old terms vanish and where the remaining families begin, not why that lower bound holds.
