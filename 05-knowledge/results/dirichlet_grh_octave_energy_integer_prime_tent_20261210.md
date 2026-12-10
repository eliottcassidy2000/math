# Octave GRH energy with integer affine prime weights

December 10, 2026. A compilation of the [one-comparison-per-octave test](dirichlet_grh_one_rational_energy_comparison_per_octave_20261210.md). A different Mellin gate makes **the individual prime weights integers**, not reciprocals with prime-dependent denominators. The full-modulus version, including \(\zeta\), uses only one common integer scale for rational log approximations and subtracts a quadratic polynomial for the principal term.

Fix \(R=a/b>1\) rational (choose \(R^2<A\) for any desired bandwidth \(A>1\)). Define the tent
\[
W(v)=(\min(v-1,R-v/R))_+,\qquad
C(p,X)=(\min(ab(p-X),a^2X-b^2p))_+=ab X W(p/X).
\]
It uses primes only in \(X<p<R^2X\), and analogously use \(C(p^2,X)\) for the square budget. At integers \(p,X\) the tent is integer valued.

For nonprincipal GRH modulo \(q\) alone, one can use the exact unweighted counts \(T_r(X)=\sum_{p\equiv r(q)}C(p,X)\), \(U(X)=\sum_p C(p^2,X)\) on each octave \(Y\le X\le 2Y\), \(Y=2^j\). With \(d=\varphi(q)\) and reduced \(r\), put \(\bar T=d^{-1}\sum_r T_r\). The claim is equivalent to
\[
 \int_Y^{2Y}\sum_r (T_r-\bar T)^2\,dX
 \le C_{a,b,q}^2 \int_Y^{2Y} U^2\,dX
\quad\text{for all sufficiently large }j .
\]
For full Dirichlet GRH including \(\zeta\), on each octave choose one common scale \(Q=Y^2\) and integers \(m_p\) with \(|m_p-Q\log p|\le2\). Such integers are computed by rational log approximation, followed by rounding. Now let
\[
T_r(X)=\sum_{p\equiv r(q)}m_p C(p,X),\quad
U(X)=\sum_p m_p C(p^2,X),\quad
I(X)= Q\,\frac{ab(R^2-1)(R-1)}2 X^2.
\]
Replace \(\bar T\) in the displayed comparison by \(I(X)/d\). The resulting one inequality per octave is equivalent to GRH for all the inducing primitive functions, including the principal one. The rational log choice need not be consistent across octaves. Use sufficiently large computable constants with slack in either criterion.

## Why this tent is an off-line detector

\(W\) is the multiplicative convolution, in \(dv/v\), of \(1_{[1,R]}(v)\) and \(v1_{[1,R]}(v)\). The two branches follow by integrating \(v/u\) over \(1\le u\le R\) and \(1\le v/u\le R\). The normalized signed counts are \(\sum_p\chi(p)p^{-2}K(X/p)\) with \(K(t)=t^{-2}W(1/t)\), up to the fixed factor \(ab\) and the normalization \(X^{-3}\). Their Mellin multiplier is
\[
M(s)=\int_1^{R^2}W(v)v^{2-s}\frac{dv}{v}
=\frac{R^{2-s}-1}{2-s}\frac{R^{3-s}-1}{3-s}.
\]
Both apparent singularities are removable. The zero lines are \(\Re s=2,3\), outside the detection strip \(1<\Re s<3/2\); vertical decay is \(O((1+|\Im s|)^{-2})\).

Under GRH the smoothed explicit formula gives an \(O(X^{3/2})\) bound for the log-weighted centered \(C\)-tallies, with an effective constant fixed by the gate and modulus (use absolute zero summation and an explicit zero count). The quantum of log approximation changes the *unscaled* weighted tally by \(O(1)\) uniformly: each error after dividing by \(Q\) is \(O(Y^{-2})\) and there are \(O(Y)\) terms of weight \(O(Y)\). Under the prime number theorem \(U/Q\asymp X^{3/2}\) on the octave, by substituting \(p^2=Xv\) in the sum weighted with \(\log p\). The principal pole integral is exactly \(I/Q=\int C(t,X)\,dt\), since the tent has base \((R^2-1)X\) and rescaled height \(ab(R-1)X\). For the unweighted option remove the prime log as usual by integrating \(p^{-v}\), giving both the centered bound and the square budget at scale \(X^{3/2}/\log X\). This proves the forward comparisons.

Conversely Parseval and the test give a raw octave square bound \(O(Y^4)\) for each unweighted or actual log-weighted centered character tally, after dividing out \(Q\) in the latter case. Indeed \(U/Q=O(Y^{3/2})\) on the log option by the prime number theorem; the log rounding contributes \(O(1)\) per normalized raw tally and does not alter the bound. Cauchy–Schwarz on each octave then bounds the absolute Mellin integral of the \(X^{-3}\)-normalized residual by \(O(Y^{\Re s-3/2})\). Summing over dyadic \(Y\) yields holomorphy throughout the detection strip. In the unweighted case the prime Dirichlet series is \(\log L(2-s,\chi)\) plus holomorphic prime-power corrections; in the log-weighted case it is \(-L'/L(2-s,\chi)\) plus those corrections. For the principal case the polynomial \(I/Q\) removes the real pole at \(s=1\); all off-line zero singularities survive because \(M\) is zero-free in the strip. Functional equations complete the equivalences.

## Integer sweep with no growing denominator

All breakpoints of \(C(t,X)\) as a function of \(X\) are \(t,\ bt/a,\ b^2t/a^2\), for integer \(t=p\) or \(p^2\). Change variable \(z=a^2X\), and multiply each tally by \(a^2\); then all knots and affine coefficients are integers. Accumulate their changes as the sorted knots are crossed. Multiplying the centered counts by \(d\) removes the mean denominator; in the principal option one further fixed factor depending only on \(a,b\) clears the coefficient of \(I\), including after \(X=z/a^2\). On each resulting interval the scaled sum of squares is a polynomial of degree at most 4, with integral coefficients and integer endpoints. Integrate powers directly with denominator dividing \(\operatorname{lcm}(1,2,3,4,5)=60\). Thus the entire comparison is a single integer comparison after fixed scaling. All counts, polynomial coefficients and powers of the endpoints are polynomial in \(Y\) for fixed \(a,b,q\), even with the common \(Y^2\) log scale. Intermediate integers therefore have \(O(\log Y)\) bits, and the sweep uses no prime-pair table or product of prime denominators.
