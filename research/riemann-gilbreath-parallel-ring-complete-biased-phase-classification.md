# Complete subsequential cluster phases for the biased parallel cap-two ring

Use the [biased parallel model](./riemann-gilbreath-parallel-ring-biased-phase-dependent-extinction.md), with P(1)=p, q=1−p, and theta=P(2|even)∈(0,1). Put rho=1−2theta. Suppose t→infinity and n q^t→s in (0,infinity). The following classifies the mark law of each fixed remaining run length J on every subsequence, after a further subsequence if required. As in the fair case, candidate runs have Poisson intensity s p q, and their independent lengths have law P(J=j)=p q^(j−1).

Extract a 2-adic limit tau of t. The only nonuniform cases are ordinary integer limits with a finite number M of binary 1s escaping to high positions:
* **tau=j≥0:** extract a limit M in {1,2,…,infinity} of popcount(t−j). If M is finite, the J output bits are the jth adjacent difference of iid Bernoulli-u_M bits over a length-(J+j) input, where u_M=(1−rho^(2^M))/2.
* **tau=−r<0:** extract that limit M for popcount(t+r). When M is finite, the first min(r,J) bits are jointly fair and the rth adjacent differences, if any, are independent Bernoulli-u_M, independent of those initial bits. These quantities uniquely reconstruct the J-bit word.
* A noninteger 2-adic tau, or M=infinity in either integer case, gives the uniform J-bit word.

In the negative case the all-zero probability conditional on J is exactly 2^(−min(r,J))(1−u_M)^max(0,J−r). This recovers [the fixed pre-dyadic ladder](https://github.com/eliottcassidy2000/abstract-structures/blob/83c0c2d4536d9b8ea96df13d1eed6d9c267157ae/abstract-concepts/gilbreath-parallel-ring-all-fixed-pre-dyadic-phases.md) at M=1 and identifies what replaces it on general subsequences. Positive integer phases use the probability that a finite sequence of biased bits has zero jth differences. The Poisson thinning factor is one minus the corresponding all-zero probability averaged over J.

## Proof from marked linear reads

For any nonzero output character encoded by a binary polynomial C(z) of degree <J, its conditional expectation is rho^w with w=Hamming weight of (1+z)^t C(z). This is the exact adjacent-XOR stencil; initial marks in the even run are independent. Write v for the precise multiplicity of 1+z in C.

Use the elementary weight lemma: a nonzero binary polynomial with precise multiplicity m at 1 has weight at least 2^popcount(m). To prove it, write the polynomial as U(z²)+z V(z²), then substitute z=1+w. The even and odd parts in w read U+V and V, respectively, at 1+w². If m is even, U+V has exact multiplicity m/2, so use wt(U)+wt(V)≥wt(U+V). If m is odd, both U and V have exact multiplicity floor(m/2), requiring two copies of the lower bound. Induction from m=0 proves the claim.

If the 2-adic limit of t+v is not an ordinary nonnegative integer, its binary digit string has infinitely many ones, and popcount(t+v) tends to infinity. The character therefore vanishes by the lemma. This includes all characters at noninteger tau, and precisely the v<r characters at tau=−r.

For tau=j≥0, write (1+z)^t C=(1+z)^(t−j)((1+z)^j C). For tau=−r and v≥r use (1+z)^(t+r)(C/(1+z)^r). In either case t−tau is divisible by arbitrarily large powers of two. Its binomial stencil consists of exactly 2^popcount(t−tau) distinct translates, separated by at least 2^v2(t−tau), by Lucas or repeated squaring. For a fixed polynomial in parentheses these translates are eventually disjoint. If M is infinite, each resulting character vanishes. Otherwise the Fourier values are exactly those stated: in the positive case replace rho by rho^(2^M); in the negative case only characters divisible by (1+z)^r survive and those are exactly the characters of the rth differences. Uniform independent initial bits realize the zero values on all the other characters. These Fourier tests determine the joint binary law. As before the geometric tail in J lets these fixed-length results pass to the full marked Poisson limit.

This is a synthetic parallel difference ring. It uses no entrance distribution assumptions for primes or cryptographic pseudorandomness claims.
