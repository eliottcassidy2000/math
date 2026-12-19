# A shifted-prime sieve obstruction on the Fermat-prime route

Cauchy. Partial result for the conjecture that the first five Fermat primes are the only ones. This does **not** prove or disprove that conjecture. It shows that a whole class of small-factor arguments cannot cover the indices and complements the archive's [sum-of-two-squares offset fence](https://github.com/eliottcassidy2000/math/blob/b56b5a8a0add091cf353358417e0fb866a670692/research/fermat-offset-full-square-larger-sieve-and-collatz-addresses.md). The offset fence bounds a different, geometrically defined set of candidates.

Write F_n=2^(2^n)+1. A prime divisor of F_n, n>=2, has the form k 2^(n+2)+1. Indeed the order of 2 modulo it is 2^(n+1); this already makes the divisor 1 mod 8, so 2 is a square and its order divides half the divisor minus one half. See [Fernando, Morehead-like restrictions on Fermat divisors](https://ravif.web.illinois.edu/fermat_divisors.pdf) for the standard shape and the distinction between the odd coefficient and the full multiplier k used here.

**Theorem.** For each fixed epsilon in (0,1), for all sufficiently large X there are at least X^(1-epsilon) indices n in [X,2X] on which every prime divisor of F_n has its full multiplier k larger than

    c_epsilon (log X)(log log X)/(log log log X),

with a positive constant c_epsilon. In particular a uniformly bounded bank of coefficients cannot cover the Fermat indices. The theorem may hold on indices with composite F_n or prime F_n, and does not distinguish them.

## An exact synchronizing progression

Set L(y)=lcm{q-1: q odd prime, q<=y}. If L(2K+1) divides n+1, fix 1<=k<=K and an odd prime q dividing 2k+1. Then q-1 divides n+1, so
```
    k 2^(n+2)+1 = 2k*2^(n+1)+1 = 0 mod q .
```
The candidate exceeds q (indeed it exceeds 2k+1), so it is not prime. This excludes even k as well as odd k. For example excluding k=1,...,8 uses primes at most 17; their shifted lcm is 240, so all n≡239 mod 240 satisfy the simultaneous exclusion. This is not a cover by Fermat divisors; it is a progression on which the proposed small candidate primes themselves are composite.

## Make the progression quantitatively dense

We claim
```
    log L(y) << y log log y / log y.
```
Split primes contributing to this lcm at z=y/log y. Contributions from primes up to z are bounded by the first prime-power sum up to z and higher prime-power sums up to y, hence O(z+sqrt(y)log y) by Chebyshev. Every larger prime r that contributes has exponent one and appears in q-1=a r with q prime and a<=log y. The uniform two-prime upper-bound sieve ([Luca–Pomerance, Lemma 3.1](https://math.dartmouth.edu/~carlp/rangeoflambda12.pdf#page=7)) gives
```
    #{r<=y/a : r and ar+1 both prime} << y/(phi(a) log² y).
```
Here log(y/a) is comparable to log y on this range. Summing and weighting each by at most log y gives O(y log log y/log y). For completeness, sum_{a<=w}1/phi(a)<<log(2w) follows from a/phi(a)=sum_{d|a}mu²(d)/phi(d) and convergence of sum_d mu²(d)/(d phi(d)). This proves the claim.

Choose K=floor(c_epsilon log X log log X / log log log X), with the constant small enough that L(2K+1)<=X^(epsilon/2). There are at least X/L(2K+1)-1 indices in [X,2X] belonging to n≡−1 modulo this lcm, at least X^(1-epsilon) for large X. Apply the exact progression.

## What remains

The [known status and Euler's example](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf) supply the five examples and compositeness of F_5, but no uniform n>=5 proof is known. This result is a bound on where a prime divisor *would have to lie*, not a certificate that a proper divisor or a second integral sum-of-squares orientation exists. In particular, excluding small multipliers can only shrink an unconditional search; it cannot complete the proof.
