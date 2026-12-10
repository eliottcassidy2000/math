# Four tetrahedra with three prescribed growing phases

December 10, 2026. Combines the [four-term retained-difference saving](pollock_four_tetrahedra_retained_difference_20261210.md), the [growing five-term normalization](pollock_five_growing_dyadic_phase_20261210.md), and the seminar's [joint phase patterns](https://github.com/eliottcassidy2000/math/commit/de0ce911516d60352cf51c93fd87c2a6d404c6e2). Four is delicate enough that there need not be a common phase for arbitrary targets. Instead the first three ordered phases can be chosen freely.

**Theorem.** Let \(R\le X^{1/153}\) be a power of two, and prescribe \(c_1,c_2,c_3\bmod R\) arbitrarily. For \(X<N\le 2X\) let \(c_4\) be the unique residue with
\[
  \sum_{i=1}^4(4c_i^3-c_i)\equiv3N\pmod R .
\]
Except for \(O_\epsilon(X^{59/60+\epsilon} R^{51/20})\) targets, there are four positive tetrahedral summands in the ordered phases \(2c_i\bmod2R\), with the fourth centered index \(O(X^{4/15}R^{1/5})\). The implied constants are uniform in the modulus and first three residues. Thus when \(R\asymp X^\eta\), \(\eta<1/153\), the exceptional proportion saves a power. Moreover, for \(0<\rho\le1\), all but \(O_\epsilon(\rho^{-1}X^{59/60+\epsilon}R^{51/20})\) targets realize at least a proportion \(1-\rho\) of their compatible ordered phase vectors. In particular **all** compatible vectors are realized for almost every target if \(\eta<1/333\).

## Mixed phases and two analytic scales

Use \(f(x)=4x^3-x\), \(G_i(y)=(f(Ry+c_i)-f(c_i))/R\), \(M=(3N-\sum f(c_i))/R\). The uniqueness of \(c_4\) follows because \(f\) is a permutation modulo \(R\). Put \(P=\lfloor X^{1/3}/R\rfloor\) and \(L=\lfloor P^{4/5}\rfloor\). Let \(S_1,S_2,S_3\) be the smooth sums on the \(P\) scale and \(T\) the fourth on the \(L\) scale. The normalized long and short polynomials \(G_i(Pt)/(R^2P^3)\), \(G_4(Lt)/(R^2L^3)\) converge uniformly in smooth bounded norms to \(4t^3\) on the chosen intervals. The real factor is \(\asymp L/R^2\): solve one large coordinate near the three equal positive large coordinates, leaving the fourth on a fixed short-scale normalized interval. The fourth centered index is \(O(RL)\).

At \(p\ge5\) all four affine substitutions \(v_i=2(Ry_i+c_i)\) are bijections and recover the same \(N\)-fiber studied in the [four-variable singular-series note](pollock_four_tetrahedra_local_cubic_discriminant_20261210.md). Its local lower bound and weighted absolute coefficient estimate are therefore uniform. At \(2\) each \(G_i\) is a permutation. At \(3\) each is identically zero mod \(3\) and has unit derivative; the factor is \(3\) as \(3\mid M\). Hence the major term is at least a constant times \(L/R^2\) times a fixed negative power of \(\log\log X\).

Take the large and small denominator cutoffs \(U=P^{1-\delta}\), \(V=L^{1-\delta}\); at cutoff \(B\) the widths are \(B/(qR^2P^3)\). On the narrow arcs both lengths complete with arbitrary power accuracy; on the broad arcs at least the three long sums do. The normalized nonlinear derivatives are \(O(B/q)\) for a long sum and \(O(B L^3/(qP^3))\) for the short sum, so on the indicated arcs the nonzero Poisson modes again can be removed by repeated integration by parts. The local-series tail and integral tail arguments from the four-term proof still apply with real scale \(L/R^2\). On the intervening arc region the squared product costs
\[
 O_\epsilon(P^3L^2 R^{-2} V^{-1+\epsilon})
\]
using the three long zero modes and the trivial bound \(L\) for \(T\).

## Minor bound and counting phase failures

The leading coefficient approximation from the growing-phase five-term argument gives \(\sup |S_i|\ll_\epsilon P^{3/4+\delta/4+\epsilon}R^{1/2}\) outside the broad arcs. The retained mixed moment is uniform,
\[
 \int |S_i|^2|T|^4\ll_\epsilon X^\epsilon(PL^2+P^{-1}L^{9/2}).
\]
Indeed the large-index derivative is \(\asymp R^2P^2\), while the maximum short difference is \(O(R^2L^3)\), so the shift limit is still \(O(L^3/P^2)\). All divisor arguments for the retained kernel use nonzero integers polynomially bounded in \(X\), with an \(X^\epsilon\) overhead; fixed nonzero quadratic coefficients and monotone ranges suffice. The long eighth and short fourth/eighth moment estimates have the same uniform divisor proof.

Apply the preceding four-term Hölder estimate to each \(|S_i|^6|T|^2\) and then Hölder across the three \(i\)'s. For the squared product \(S_1S_2S_3T\) this gives
\[
 O_\epsilon\!\left(P^3L^2P^{-1/20+\delta/4}R^{1/2}X^\epsilon\right)
\]
outside the broad arcs, since \(L=P^{4/5}\) up to rounding. The intermediate-arc bound is smaller. Divide by the square of the major lower bound to count the exceptions for a specified quadruple of phases. For a fixed first triple there are \(R\) possible fourth phases. After summing these, absorbing logarithms and small \(\delta\) into \(X^\epsilon\), the exception count is
\[
 O_\epsilon(P^{59/20} R^{11/2}X^\epsilon)
 =O_\epsilon(X^{59/60+\epsilon} R^{51/20}).
\]
Each target has exactly \(R^3\) compatible ordered vectors. Sum the fixed-first-triple failure bound over all first triples and divide by \(\rho R^3\) to obtain the failed-proportion estimate. For the absence of *any* failed vector use the raw sum instead, which is \(O_\epsilon(X^{59/60+\epsilon}R^{111/20})\) and saves a density power when \(\eta<1/333\).
