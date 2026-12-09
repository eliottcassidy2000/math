# Overnight GRH pass 3: the level-108 three-reader test

## Benchmark: a prime, a positive binary form, and a signed partition

Let K = Q(cuberoot(2)), E = Q(sqrt(-3)), and L = KE. The S3 representation on the sum-zero part of the three permuted roots has L-function Z(s) = zeta_K(s)/zeta(s). Thus zeta_L(s) = zeta_E(s) Z(s)^2. Stripping the abelian factor leaves precisely the zeros of this degree-two Artin function. This is a benchmark for that reduction, not a claim to prove its GRH. The corresponding known modular form is [108.1.c.a](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/108/1/c/a/), with [Artin label 2.108.3t2.b.a](https://www.lmfdb.org/ArtinRepresentation/2.108.3t2.b.a).

Here is a self-contained finite comparison once the standard theorems on Hecke theta series and eta quotients are used. The order-three Hecke character for L/E has conductor (6). Indeed, the Artin conductor of its induction is |disc(K)| = 108 by conductor–discriminant for the permutation representation 1 + standard; induction gives conductor norm 108/3 = 36, and (6) is the only ideal of that norm in E. The Eisenstein integers have class number one; modulo 6 the unit group has size 18 (3 modulo 2 and 6 modulo 3). Dividing by the six distinctly reduced global units leaves ray class group C3. The rational scalar units modulo 6 are just ±1 and are already removed, so the ring class group of conductor 6 is the same. Its reduced primitive forms (discriminant −108) are Q0 = x²+27y² and Q± = 4x²±2xy+7y². A norm coprime to 6 has as many ideals in a class as half the representations by the corresponding form. The two nontrivial classes have equal norm counts (complex conjugation) and their two character values sum to −1. The Hecke theta coefficient is therefore (r_Q0(n)−r_Q+(n))/2 for gcd(n,6)=1, and zero at other n because the primitive character omits both conductor primes.

The eta product f(τ) = η(6τ)η(18τ) has weight one, level 108 and character (−3/·). The eta congruences are 6+18=24 and 108/6+108/18=24; all cusp orders are positive by the eta cusp order formula. Compare to the Hecke theta form in the same space. The index is 216, so the weight-one valence/Sturm bound is 18. Both have coefficient 1 at 1, −1 at 7 and 13, and zero at all other indices 0 through 18. Thus they agree without using the experimental range.

For p≥5, the three readings of a_p are therefore identical:
* #roots of x³=2 over F_p, less one;
* 2 if p=x²+27y², −1 if p=1 mod 3 and not represented, and 0 if p=2 mod 3;
* for p=6m+1, the oriented count of pairs (r,s) of integer pentagonal indices with P(r)+3P(s)=m, each weighted (−1)^(r+s), where P(r)=r(3r−1)/2. This follows by Euler's pentagonal identity for the two eta factors.

In the split case the first two are also equivalent to the 2^((p−1)/3)=1 mod p test. These are structurally different readers of the same coefficient. The paired pentagonal forms permit signed counting, but do not turn the Euler logarithm into an unsigned partition function.

For the previous short-window test the prime-power clock is especially transparent. On a split prime the trace of every power is 2. On a transposition prime it is 0 at odd powers and 2 at even powers. On a 3-cycle prime it is 2 exactly at powers divisible by 3, and −1 otherwise. Consequently the logarithmic-derivative input at p^j carries the two- and three-step clocks, not a_p^j; a global clock for the power index needs only mod 6, but still needs the local prime class.

## A genuinely positive real kernel that is too weak, proved at every finite rank

Set F(y)=f(iy/sqrt(108)). Eta inversion gives F(1/y)=y F(y). The product shows F(y)>0 for every y>0. Consequently phi(u)=exp(u/2)F(exp(u)) is even, strictly positive, and rapidly decaying at both ends (in fact double-exponentially down to an exponential prefactor). The completed centered function is exactly
\[
\Lambda(1/2+z)=\int_{\mathbb R} e^{zu}\phi(u)\,du.
\]
This follows from the Mellin integral first in a right half-plane, then by entire continuation. It gives every additive real Gram inequality: for any *distinct* real s_i, the matrix with entries Λ(1/2+s_i+s_j) is positive definite. The quadratic form is the integral of the square of a real exponential polynomial, and that polynomial cannot vanish identically unless all coefficients vanish. It also proves positive completed values throughout the real axis.

**An obstruction with the same level-108 shape.** For any a,δ>0 use the new positive, even, rapidly decaying density
\[
\phi_{a,\delta}(u)=
  \frac{\cosh(a\delta)\phi(u)+\tfrac12\phi(u-a)+\tfrac12\phi(u+a)}
       {1+\cosh(a\delta)}.
\]
Its transform is Λ(1/2+z) times (cosh(aδ)+cosh(az))/(1+cosh(aδ)). It keeps the functional equation, normalization at the center, strict positivity of all additive real Gram matrices, and the entire order-one bound. Yet it has zeros at z = ±δ+(2k+1)πi/a for every integer k. Take 0<δ<1/2 to put those zeros in the critical strip; take a small to move the defects past any prescribed height while approximating the original transform on every fixed compact. The construction deliberately does *not* preserve the Euler product. Thus even the full additive Gram hierarchy plus reflection, correct strip and analytic order cannot serve as a GRH certificate on that information alone. This does not obstruct the earlier **Pick/Bernstein** hierarchy, which samples the logarithmic derivative in the squared-zero coordinate rather than the Mellin transform itself.

## The square-root estimate that does not settle prime cancellation

For n≤X coprime to 6, each quadratic-form count is the number of points from a fixed collection of residue classes modulo 6 in an expanding ellipse. Both forms have the same determinant, 27, and both have exactly 12 of 36 residue classes with output coprime to 6: modulo 2 a nonzero linear form gives the 2 allowed residues out of 4, and modulo 3 a nonzero square of a linear form gives 6 allowed residues out of 9. Uniformly over these finitely many cosets, area over covolume counts lattice points with error O(sqrt(X)+1), by covering the boundary with fundamental cells. The main terms cancel. Thus sum_{n≤X} a_n = O(sqrt(X)) directly from the paired lattice geometry. This counts *all* norm coefficients. It is not a bound on sum_{p≤X} a_p log p, nor on −Z'/Z, the stream needed in the prime-window proof. Positivity of real Mellin samples and cancellation of the raw expansion are both already available here, so that missing logarithmic-derivative passage is a concrete test for any proposed new certificate.

## Replay

Run node replay.js 10000. It checks the finite identity coefficients, the paired pentagonal / Eisenstein equality through 10,000 and the literal cubic-root interpretation at 1,227 good primes. The proofs above do not depend on extending that search. 
