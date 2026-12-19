# A bounded rational-chart obstruction to a second Fermat orientation

The first five Fermat numbers are the only known Fermat primes; ruling out every later prime is open. See the [Fermat Search project](https://www.fermatsearch.org/) and [PrimePages status](https://t5k.org/top20/page.php?sort=FermatDivisor). The [Gaussian/Berggren criterion](./sixty-modular-curvature-fermat-primitive-orientation.md) identifies compositeness on this ladder with a second primitive sum-of-two-squares orientation. This note rules out a class of proposed constructions of that second orientation, not the existence of any later Fermat prime.

Fix k≥0, D=2^k, and write M=2^(2^(n−1)), S=2^(2^(n−1−k)), so M=S^D and n≥k+1. A chart proposes a,b as rational functions of S with rational coefficients. Each coordinate is written as P(X)/Q(X) or R(X)/T(X), in coprime integral numerator/denominator form (remove common scalar factors as well). Let d bound all four polynomial degrees and H≥1 bound all coefficient magnitudes.

**Result.** If
```
S > max(2H+1, 2 ((d+1)^(1/2) H)^(2d), 1+4(d+1)^3 H^4)
```
and the evaluated chart gives integral a,b with a²+b²=M²+1, then either it is the canonical orientation up to signed coordinate swaps, or its coefficient height satisfies H≥2^(n+2)+1 (for n≥2). Moreover a fixed norm-preserving noncanonical rational chart can give an integer orientation on **at most one** Fermat rung. In particular a fixed finite collection of rational charts in fixed iterated square-root scales cannot supply the second orientation at every large n. Even if the charts vary with n, a bounded degree with sub-2^n coefficient height cannot work on all large n.

## Integrality converts a rational function into a polynomial

If Q is nonconstant then integrality forces Q(S)|P(S). The resultant is a nonzero integer linear combination of P and Q with integer polynomial coefficients, so Q(S) divides Res(P,Q). Hadamard's bound on the Sylvester matrix gives |Res(P,Q)|≤((d+1)^(1/2)H)^(2d). Yet for S>2H+1, |Q(S)|>S/2 by domination of its leading term. The first two bounds in the result exclude this. Apply the same argument to T.

Regardless of this step, on clearing denominators the proposed norm identity has discrepancy polynomial

    P²T² + R²Q² − (X^(2D)+1)Q²T².

Each coefficient has absolute value at most 4(d+1)^3 H^4. A nonzero integer polynomial with such a bound has no root above 1+4(d+1)^3 H^4, by the leading-term bound. Hence the chart above the threshold is a polynomial norm identity over Q, not merely a one-rung coincidence.

## All polynomial identities in a root scale

In Q(i)[X], the factors X^D+i and X^D−i are conjugate irreducibles. For either factor, a root is a primitive 4D-th root of unity, with degree 2D over Q and with i already in its field. Its degree over Q(i) is D. Therefore if A²+B²=X^(2D)+1, the only possibility in the factorization (A+iB)(A−iB) is

    A+iB = C (X^D±i),      C∈Q(i), C·conj(C)=1.

Each factor must be allocated to exactly one conjugate polynomial, so there is no further split even after adjoining a fixed iterated square-root scale. Write C=(u+iv)/w, gcd(u,v,w)=1, u²+v²=w², w>0. For w=1 this is a canonical signed swap. Otherwise gcd(u,w)=gcd(v,w)=1, since any prime dividing a leg and the hypotenuse divides the other leg. Thus the common reduced scalar denominator in each coordinate polynomial is w, and w≤H. Integrality requires w|(uM∓v) and w|(vM±u); eliminating v gives w|M²+1. Since different Fermat numbers are pairwise coprime, a fixed w>1 works at most once.

Every prime ell dividing F_n has ord_ell(2)=2^(n+1). For n≥2 it is 1 mod 8, so 2 is a square modulo ell and the order divides (ell−1)/2. Thus every prime divisor of w is ≥2^(n+2)+1, yielding the coefficient-height bound. As a concrete sharp-style check of the rotation mechanism, the known second orientation at F_5 is obtained with C=(609+200i)/641, M=65536; it gives (62264,20449), and 641 cannot give another Fermat rung. The equation and integrality check were replayed with integers.

The [rational-ray height fence](./fermat-rational-ray-height-fence.md) asks where a true second orientation could occur. The present obstruction instead asks what can generate it: a bounded rational template cannot evade the fixed denominator. From the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md), this is a local-chart versus common-base distinction. From the [shared-offset sieve](./fermat-shared-offset-multi-rung-power-sieve.md), sharing the input across rungs is stronger than independent local solvability. None of these results produces an orientation on an unresolved rung. The remaining route must use genuinely rung-dependent arithmetic or a construction not captured by these rational charts.
