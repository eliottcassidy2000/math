# Keep an exterior root: a two-sided exponential ζ(7) bracket

The [equally weighted root filter](https://github.com/eliottcassidy2000/math/commit/fec390dba91c1585367fe2b02b985bf095b36c5c) kept the endpoint at 1 and killed all other roots. Instead keep exterior evaluations and suppress 1. There is no need to subtract the Taylor density in this construction.

Let \(w(x)=(-\log x)^6/[720(1-x)]\) and \(W_d(y)=d y^{d-1}w(y^d)\), so \(\int_0^1W_d=\zeta(7)\). A monomial \(y^j\) has moment \(\zeta(7,1+j/d)\). Relative to the representative \(a=r/d\) with \(r\in\{1,\ldots,d\}\) and \(r\equiv j\bmod d\), subtract the rational amount
\[
R_d(j)=d^7\sum_{\substack{1\le k\le j\\k\equiv j\bmod d}}\frac1{k^7}.
\]
For \(\sum q_jy^j=P(y)^2\), these amounts sum to \(R(P)=\sum q_jR_d(j)\). Modulo \(y^d-1\) the coefficient sums determine which infinite Hurwitz terms survive; see [DLMF §25.11](https://dlmf.nist.gov/25.11).

## Cubic, from below

Let \(z=e^{2\pi i/3}\). If \(P(1)=0,\ P(z)=b(z-z^2)\), \(b\in\mathbb Q\), then \(P^2\equiv b^2(y+y^2-2)\pmod{y^3-1}\). Since the two nonzero residue sums together are \((3^7-1)\zeta(7)\),
\[
\int P^2 W_3=2184b^2\zeta(7)-R(P),\qquad 2184=3(27^2-1).
\]
Put \(u=y(1-y)\) and \(P_m=uT_m(32u^2-1)\), with \(T_m\) the Chebyshev polynomial. On \([0,1]\), \(u^2\in[0,1/16]\) so \(|P_m|\le1/4\). At \(z\), \(u=z-z^2,\ u^2=-3\), so the argument is \(-97=3-100\). Thus \(b=T_m(-97)\) and the rational lower approximant \(R(P_m)/(2184b^2)\) has positive error at most \(\zeta(7)/(16\cdot2184 T_m(97)^2)\). The rate base satisfies \(97+56\sqrt3=(2+\sqrt3)^4\).

The logarithmic optimal error per degree in this affine space tends to \(-2\log\rho_3\) where \(\rho_3+\rho_3^{-1}=2+2\sqrt3\). For the upper construction use adjacent Chebyshev polynomials at \(2z-1\), whose leading complex values are successive powers of the ellipse parameter \(\eta\) with \(|\eta|=\rho_3\); their determinant is asymptotically a nonzero constant times \(\rho_3^{2n-3}\). Inverting the two rational coordinates over \(\mathbb Q(z)\) uses coefficients \(O(\rho_3^{-n})\); multiply by \(1-y\) to preserve the zero at 1. For the lower bound, on any closed interior subinterval \(J\) the weight has a positive lower bound. The degree-\(n\) polynomial norm inequality there is \(\|P\|_{\infty,J}\le O(n)\|P\|_{L^2(J)}\) by the Legendre kernel. The exterior Chebyshev expansion gives \(|P(z)|\le O_J(n)\rho_J^n\|P\|_{L^2(J)}\). Expand \(J\) toward \([0,1]\) to get \(\rho_J\to\rho_3\). The optimum is a positive rational approximation gap since its Gram quadratic part and affine mixed terms are rational.

## Dyadic, from above, with a faster per-degree exponent

The ζ coefficient in a polynomial moment is the signed evaluation \(64\operatorname{ev}_1-63\operatorname{ev}_{-1}\). If \(P(1)=0\), then
\[
\int P^2W_2=-63 P(-1)^2\zeta(7)-R(P).
\]
Take \(P_n=(1-y)T_{n-1}(2y-1)\). This is bounded by one on \([0,1]\), but \(P_n(-1)=2T_{n-1}(-3)\). The rational **upper** approximation is \(-R(P_n)/(252T_{n-1}(3)^2)\), with positive excess at most \(\zeta(7)/(252T_{n-1}(3)^2)\). Here \(\rho_2=3+2\sqrt2>\rho_3\), so this reflected branch is faster per polynomial degree. The interior-interval lower bound from the cubic proof, applied at \(-1\), gives the sharp exponent \(-2\log\rho_2\) for the optimized dyadic affine problem. For any even root order \(d\), retaining just \(-1\) gives coefficient \(-63(d/2)^6\), using the alternating sum of the \(d\) Hurwitz representatives. It has the same exterior rate, with extra polynomial degrees spent on the extra zeros.

## Exact degree-18 check

The cubic and dyadic families bracket ζ(7) in an interval of width \(7.042194\cdot10^{-24}\) or less. The rational endpoints in numerator/denominator form are:

- lower: 315276509839873102193524469900868909704095690720186868730943374046846400821604124362652392640362210627385275893 / 312665974887646822012662032532525311683037349975628726115140686723154810195200763444706009676914400000000000000;
- upper: 59728775364406695182662455195957979311383237436537658664748883891107367194702957582240368758260872016297852583789 / 59234212493796231780709199995437382609429065835319341499587208384071071892175128479222449306099663228906250000000.

Replay with integer polynomial coefficient lists, \(T_0=1,\ T_1=x,\ T_{j+1}=2xT_j-T_{j-1}\), and the displayed finite rational sums. The reduced denominators have 111 and 113 digits. The positive integrals certify the direction without any numerical computation of ζ.

## Direct arithmetic cost is still too large

For the earlier **equal-residue** \(q\)-root filter and a fixed number of Taylor subtractions, the least scalar clearing all rational moment parts through index \(N\) has logarithm \(7\psi(N)+O(\log N)\), where \(\psi(N)=\log\operatorname{lcm}(1,\ldots,N)\). Indeed the rational part is formed by the fixed filter \((1+y+\cdots+y^{q-1})^2\), whose top coefficient is one. For every prime above a fixed constant, test \(j=p^e-(2q-2)\) for the maximal power \(p^e\le N+2q-2\). The unique top harmonic summand has valuation \(-7e\) (its normalized coefficient is \(\pm1/q\)), the remaining harmonic terms have valuations at least \(-7(e-1)\), and the finitely shifted beta denominators have valuations at least \(-e\) once the fixed small primes are excluded. The matching upper bound uses the ordinary harmonic lcm and fixed shifts for the beta terms; the same lcm power seven handles the beta denominators up to fixed constants. Fixed small primes and fixed endpoint shifts contribute \(O(\log N)\). This is not a lower bound for the final reduced quotient of either exterior family. No irrationality result follows.
