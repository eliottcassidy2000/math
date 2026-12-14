# Prime distribution of nonbasic double Type II rows

Fix an integer m≥4 and 0<θ<1. For a prime p not dividing m let Zθ(p) count nonbasic double Type II rows with smaller scaled denominator Y≤p^θ. A double is called nonbasic if its two colliding divisors do not have form (g,gmY). As p runs through primes up to X, **Zθ converges in distribution and in mean** to the corresponding count for a Haar-random profinite unit. In particular for m=4 at least **70% of primes in the limit** have no such nonbasic double row in this sublinear window. This says nothing about first witnesses, basic double rows, or the full Erdős–Straus conjecture.

## Exact limiting mean

Use the [inverse Pell classification and two-level count](https://github.com/eliottcassidy2000/math/commit/0441de768d1717665716684e75fc8a1deb978fd5). Write Y_r(w)=m w A_r B_r with r≥1 for the nonbasic levels. Each w gives tau(w) distinct reduced prime residue classes modulo mY_r(w)−1. If two parameters land on the same row, the classes still differ because the collision pair has a deterministic inverse and a class cannot contain three divisors. Thus the limiting mean is
```
μ_m = sum_{r>=1,w>=1} tau(w) / phi(m Y_r(w)-1).
```
[Hadamard’s profinite argument](https://github.com/eliottcassidy2000/math/commit/97753e287dbb4c4f710c622c9e604ab86ae44d88) gives convergence and almost-sure finiteness for the Haar model. A simple explicit bound is
```
μ_m <= 2 sum_{r>=1} m^(-2r-1) ζ(r+1/2)^2
    <= 18 / (m(m²-1)).
```
Indeed φ(n)≥sqrt(n/2) follows by checking prime powers and using the worst factor 1/sqrt(2) only at the prime 2. Since mY−1≥mY/2 and mY_r(w)≥m^(4r+2) w^(2r+1), each summand is at most 2 tau(w) m^(-2r-1) w^(-r-1/2). The divisor series is ζ(s)², and ζ(3/2)≤3 by the integral test.

## Uniform tail over actual primes

Fix a truncation T. For the finitely many rows Y≤T and all sufficiently large p, the ordering cutoff p>mT² holds and the sublinear window contains the rows. Hence whether the prime realizes any of these classes depends only on p modulo the lcm of their moduli. The prime number theorem in arithmetic progressions gives exactly the Haar joint limit for this truncated count.

For a row T<Y≤X^θ, put D=mY−1. Whether or not the ordering is automatic, its contribution for actual primes is bounded by the corresponding reduced residue counts. For large X, D≤mX^θ<X and log(X/D)≥(1−θ)log X/2. By Brun–Titchmarsh (in the form used by [Jiang, Section 6](https://arxiv.org/html/2609.09204v1#S6)), each class contributes at most 4X/((1−θ)φ(D) log X). Dividing by π(X) bounds the empirical tail mean by a constant depending on θ times the tail of μ_m. This tends to zero as T grows, uniformly in large X. The Haar tail mean is the same summable tail without that constant. Markov’s inequality then controls the probability that a tail row changes the count, so the limiting distributions agree, and the same truncation proves convergence of the means. No independence of the residue events is needed.

For m=4 the upper bound on μ_m is 3/10. Markov gives Haar probability at least 7/10 for the count to be zero, and the prime distribution inherits it. The result needs θ<1 for the uniform Brun–Titchmarsh margin; the range Y comparable to p is not covered.
