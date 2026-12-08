# Quartic meshes for the prime-area sign: nine-fourths, parity and tangent legs

**PROVED equivalent tests and exact transports for ordinary RH. No new proof of RH.** This follows the [half-prime and wedge moment session](rh_prime_area_half_primes_and_quartic_moments_20261208.md) and the concurrent [integrated \(\pi-\mathrm{li}\) and reciprocal quartic](rh_mobius_quartic_prime_area_20261208/README.md). Inheritance for the new controls: [nine-fourths incidence and six-step signs](factorization_9_4_hexagon_19_20261208/README.md), [four-state Moore routing](mixed_moore_four_state_tiles_20261127/README.md), [three-halves support](tournament_fourier_three_halves_defect_20261202/README.md), [dyadic Pythagorean atlas](385_49_11_complete_dyadic_triangle_and_projective_sequence_atlas_20261208.md), and [apex/slot cancellation](pythagorean_apex_and_slot_cancellation_20261208/README.md). The number \(9/4\) will be a square-area scaling and an Euler anchor here, not a matrix multiplication exponent.

## 1. The literal \(9/4\)-area criterion at scaled primes

Write \(A(X)=\sum_p(X-p)_+\log p\), \(D_\lambda(X)=A(\lambda X)-\lambda^2 A(X)\). From the preceding RH bounds, \(\lambda=3/2\) is admissible: under RH
\[
 D_{3/2}(X)\ \ge\ (0.08646538\ldots-o(1))X^{3/2},
\]
using \((2/3)(\lambda^2-\lambda^{3/2})-(2+\gamma_{\!E}-\log(4\pi))(\lambda^2+\lambda^{3/2})\). Between successive scaled primes \(2Q/3\), \(D_{3/2}\) is concave because only the unscaled primes can put downward slope jumps inside. Hence RH is equivalent to
\[
 A(Q)\ge (9/4)A(2Q/3)\quad\text{for every sufficiently large prime }Q.
\]
Taking four times the difference gives the **exact** multiplicand condition
\[
 \prod_{p\le2Q/3}p^{\,5p-2Q}
 \prod_{2Q/3<p\le Q}p^{\,4(Q-p)}\ \ge 1 .
\]
The lower-band sign turns at \(2Q/5\). The integers \(3,2,5\) appear because \(9-4=5\); in the Euclid chart \((3,2)\) this difference of squares is the odd leg of \((5,12,13)\). This is a literal coefficient identity, not a restriction that \(Q\) itself be a hypotenuse. At doubling the exact sites remain \(Q/2\); for odd \(Q\) these lie in the shifted half-integer class. In either case the sign refers to actual \(\log p\) weights. The \(K_6\) Gram quotient and any 9/4 tensor mechanism do not impose this multiplicative inequality.

## 2. Quartic meshes still detect the sign (no interpolation assumption on primes)

Let \(x_1<x_2<\cdots\to\infty\) be any deterministic real mesh with gaps \(x_{j+1}-x_j=O_\epsilon(x_j^{3/4+\epsilon})\) for every \(\epsilon>0\). For fixed \(\lambda\ge4/3\), RH is equivalent to eventual \(D_\lambda(x_j)\ge0\). It is also equivalent to eventual \(B(x_j)\le0\), where \(B(X)=\int_2^X(\pi(t)-\operatorname{Li}_2(t))\,dt\) with \(\operatorname{Li}_2=\int_2^t du/\log u\); replacing \(\operatorname{Li}_2\) by the conventional \(\mathrm{li}\) changes only an \(O(X)\) term.

The point is a **one-sided chord bound**, not a bound on the first derivative. On \([a,b]\) of length \(L\), the chord minus the function equals \(\int K_{a,b}(x,u)\,df''(u)\) for the nonnegative Dirichlet Green kernel
\[
 K_{a,b}(x,u)=(\min(x,u)-a)(b-\max(x,u))/L,\qquad 0\le K\le L/4.
\]
For \(D_\lambda\) and a lower bound, only the upward jumps \(\lambda\log p\) at \(p/\lambda\) matter. There are at most \(\lambda L+1\) such interior sites, so
\[
 D_\lambda(x)\ge\operatorname{chord}(x)-(\lambda L/4)(\lambda L+1)\log(\lambda b).
\]
The unscaled-prime jumps can only help this lower bound. For \(B\) and an upper bound, use \(B''=\sum_p\delta_p-du/\log u\). The positive prime jumps help; the continuous negative curvature costs at most
\[
 B(x)\le\operatorname{chord}(x)+(x-a)(b-x)/(2\log a)
       \le\operatorname{chord}(x)+L^2/(8\log a).
\]
These inequalities do not need prime gaps, a prime-counting asymptotic, or an independence hypothesis. With the assumed mesh the loss is \(O_\epsilon(X^{3/2+\epsilon})\) for every \(\epsilon>0\). If there is a zero off the line, take \(1/2<\sigma<\Re\rho\); the one-sided Landau obstruction still applies after adding a sufficiently large \(KX^{1+\sigma}\) on the appropriate side. For \(D_\lambda\) the bad pole is not erased by its dilation multiplier; for \(B\) the first-prime transform has a nonremovable logarithmic singularity, equivalently a pole after differentiation, as in the [integrated note](rh_mobius_quartic_prime_area_20261208/README.md). The forward implications are the known conditional all-real signs. This also works for either sign test with errors \(O_\epsilon(X^{3/2+\epsilon})\) on the mesh.

**Concrete parity and Pythagorean clocks.** Each of the following gives a standalone sign test, not a requirement to take their union:
- \(X_j=(j/2)^4\), \((2j)^4\), or \((2j+1)^4\). The first is the natural-plus-half-integer clock; the latter two keep only one parity.
- From the consecutive-parameter triples \((a_j,b_j,c_j)=(2j-1,2j(j-1),2j(j-1)+1)\), take \(X_j=a_j^4\), or \(X_j=b_j^2\), or \(X_j=c_j^2\). These are respectively fourth powers of the odd leg, squares of the even leg, and squares of the hypotenuse. Each is quartic in \(j\) with consecutive gaps \(O(X_j^{3/4})\).
- Multiplying any one such mesh by \(9/4\) keeps the test; it does not change the gap exponent. There are only \(O(X^{1/4})\) sites up to \(X\) for each of these clocks.

This fourth power comes from the quadratic interpolation loss paired with the \(X^{3/2}\) integrated prime scale, not from the degree of a polynomial in a matrix algorithm. A proof of the sign on one of these named quartic meshes would suffice. The mesh theorem does not supply the signs there. Without more arithmetic, the quadratic modulus of the chord is real: a convex quadratic with bounded curvature and zero endpoint values has depth of order \(L^2\) at the midpoint. Merely increasing the mesh gaps beyond the critical exponent cannot be justified by the same uniform curvature argument.

## 3. Naturals plus halves for the factorial Möbius row

Let \(C(X)=\sum_{n\ge1}(X-n)_+\log n\) and \(T(X)=\int_0^X\log(\lfloor2t\rfloor!/\lfloor t\rfloor!^2)\,dt\). Exactly \(2T(X)=C(2X)-4C(X)\). The two half-cells in \(t=n+u\), \(0\le u<1\), give respectively
\[
 \log\binom{2n}{n},\qquad \log\binom{2n}{n}+\log(2n+1).
\]
This is a real arithmetic split, before the signed Möbius sum. For example at \(X=m+1/2\) there are \(m\) whole cells plus half the next binomial window. Writing \(F^\mathrm{odd}(X)=\sum_{n\ {\rm odd}}(X-n)_+\log n\) and \(J(X)=\sum_{n\ge1}(X-n)_+\) also gives the exact even/odd decomposition
\[
 F^\mathrm{odd}(X)=C(X)-2C(X/2)-2\log 2\,J(X/2).
\]
The \(\log 2\) term is compulsory when scaling the multiplicand \(n=2m\).

From the inherited factorial inversion, the actual Mangoldt area difference for doubling can be written
\[
 D_{2,\Lambda}(X)=2\sum_{k\ {\rm odd}}\mu(k)k\,\bigl[T(X/k)-2T(X/(2k))\bigr].
\]
Indeed the even Möbius multipliers \(2k\) contribute \(-\mu(k)\) when \(k\) is odd, and the multiples of four vanish. Removing prime powers adds the previously identified square-prime bias \((2/3)(4-2\sqrt2)X^{3/2}+o(X^{3/2})\); the \(2\)-power family alone is \(O(X\log X)\) at this scale. Thus the factorial formulation can be attacked using just **odd** multipliers and a paired central-binomial/odd-factorial window. Positivity on each half-cell does not give positivity of the signed odd sum, and the arguments \(X/k\) are not all half-integers even when \(X=Q/2\). This is the exact place where a parity transfer must retain scale as well as sign.

## 4. Nine-fourths Euler anchor for the squared reciprocal-quartic defects

Use the concurrent reciprocal-quartic coordinate \(r=(\rho(1-\rho))^{-1}\) and its defect \(D_{\rm quartic}=\sum(\Im r)^2\), since the reduced quartic discriminant is \(-4(\Im r)^2\). Put \(z=\rho-1/2=x+iy\), \(a=3/2\), \(d=a^2=9/4\), and
\[
 v=(d-z^2)^{-1}=\frac{r}{1+2r},\quad t=dv,\qquad
 U_\pm=|a\pm z|.
\]
Because \(U_\pm^2=(a\pm x)^2+y^2\), the two actual Pythagorean legs are \(a\pm x\) and \(y\). We have \(|d-z^2|=U_+U_-\), so the centered Euler-jet ellipse of the [prior 9/4 row criterion](signed_transports_and_arithmetic_readouts_20261208.md#4-dirichlet-grh-as-one-euler-jet-row-energy) satisfies
\[
 |t|+|1-t|=(U_+^2+U_-^2)/(2U_+U_-),\qquad
 (|t|+|1-t|)^2-1=\frac{9x^2}{|d-z^2|^2}.
\]
Thus, root by root,
\[
 (\Im v)^2=
 \frac{y^2}{d\,|d-z^2|^2}\bigl((|t|+|1-t|)^2-1\bigr),
 \qquad
 (\Im r)^2=|1+2r|^4(\Im v)^2.
\]
The weights are positive because the nontrivial zeros have \(y\ne0\). These equalities link the squared quartic defects and the ellipse gap with the actual Pythagorean data; matching a numerical 9/4 from another matrix does not give a bound on either.

An exterior arithmetic read of **one side** of the needed Gram identity is explicit. Count one term per reflected pair \(z,-z\), with multiplicity; keep complex conjugate pairs. Let \(L=\xi'/\xi\) and \(G_2(w)=\xi(1/2+\sqrt w)\), well-defined by evenness and of order at most \(1/2\). The genus-zero product gives, at \(w=d\),
\[
 \sum v^2=-\left(\frac{G_2'}{G_2}\right)'(d)
        = \frac{2}{27}L(2)-\frac19 L'(2).
\]
The second equality follows from \(G_2'/G_2(a^2)=L(1/2+a)/(2a)\). Both jets on the right are accessible from the ordinary absolutely convergent Euler series and the completion. The true target is
\[
 \sum |v|^2-\left(\tfrac{2}{27}L(2)-\tfrac19 L'(2)\right)
       =2\sum(\Im v)^2,
\]
a nonnegative quantity. A complex-bilinear Gram diagonal computes the signed square, whereas the Hermitian Gram diagonal computes the modulus square. Their distinction persists even if one also matches the first signed moment: for real \(u\), \(b>\epsilon>0\), the four marks \(u\pm b,u\pm i\epsilon\) match the first two signed moments of the two copies each of \(u\pm\sqrt{(b^2-\epsilon^2)/2}\), but the Hermitian energies differ by \(4\epsilon^2\). This is a finite hostile control for any argument that replaces the missing norm by another signed matrix product; it is not a model of the zeta spectrum.

**Next gate.** Either prove the integrated sign on one of the specified quartic clocks (or the 9/4 multiplicand at the actual \(2Q/3\) sites), or get a bound on the Hermitian norm from prime-side data that forces equality with the signed Euler jet. Standard nonnegative energy inequalities already give the *opposite* direction. The earlier [compact long-Möbius reduction](grh_dyadic_compact_mobius_reduction_20261208.md) removes Type I terms using signed filters; that filtering cannot be imported as a positivity-preserving operation on the factorial half-cells.
