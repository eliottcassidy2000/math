# Fermat factors give an exact height cutoff in Euler's quaternion frame

[Euler's finite-prime lift](https://github.com/eliottcassidy2000/abstract-structures/blob/975b1738f73a731be1615998fbae92471c7ff5a5/research/quaternion-marked-rank-dyadic-obstruction-disappears-at-eight.md) supplies the primitive Q16 frame over Z₂ but the same rank is impossible globally. This note quantifies its failure in a **single marked integral coefficient**, and finds exactly when the first height floor is attained.

Let O=Z[ζ₈] with complex conjugation, F=Q(√2), and H(c)=max_σ|σ(c)| over the complex embeddings. Require c conj(c)≡−1 mod 2^n O, n≥1. This is the condition that the primitive quaternion generator has the prescribed square at depth n. It is solvable for every n by Euler's dyadic lift. Write h_n for the minimum possible H(c).

**Height law.** Always h_n≥√(2^n−1). Equality holds exactly when n is a power of two. If equality fails, h_n≥√(2^(n+1)−1), and this second floor is attained whenever n+1 is a power of two. More generally the next power of two N≥n gives the unconditional upper bound h_n≤√(2^N−1).

## Why the lower bounds come from the same frame

The defect divided by the modulus is

    t = (c conj(c)+1)/2^n ∈ O ∩ F = Z[√2].

It is positive at both real embeddings. Write t=a+b√2. If t=1, then H(c)²=2^n−1. Otherwise a≥2: a is a positive integer, and when a=1 positivity forces b=0. Hence max σ(t)≥2 and H(c)²≥2^(n+1)−1. Equality there forces t=2. If all conjugates of c were bounded as n grew, this same-frame arithmetic comparison would eventually be impossible.

## The exact norm test; no assumptions on Fermat primes

A positive integer 2^n−1 is of the form c conj(c), c∈O, iff n is a power of two.

*Suppose n=2^r.* Factor 2^n−1 as the product of 2^(2^j)+1 for 0≤j<r. The first factor 3 is the norm of 1+i√2. Every subsequent factor is the norm of 2^(2^(j−1))+i. Multiplying the actual coefficients gives the norm in the same marked frame, with every conjugate of the prescribed absolute value. The empty product handles n=1.

*Suppose n has odd part u>1.* Each prime p dividing 2^u−1 has odd doubling order, so 2 is a square modulo p (it belongs to an odd-order cyclic subgroup). Thus p≡1 or 7 mod 8. Because 2^u−1≡7 mod 8, there is a prime p≡7 mod 8 with odd valuation. Write n=2^r u. The other factors in 2^n−1=(2^u−1) product_(j<r)(2^(2^j u)+1) do not contain this p: their residues are 2 modulo p. Hence the valuation at p remains odd. But p splits and is unramified in F, and at each place above p the extension F(i)/F is unramified quadratic, as −1 is nonsquare modulo p. A relative norm therefore has even valuation there, a contradiction. For the equality case of the second floor, repeat the same norm test on 2^(n+1)−1.

The certificate is especially small at n=3: depth three below the first missing floor would require norm 7, which is impossible; height √15 is realized by (1+i√2)(2+i). This is a statement about a cyclotomic norm and its real height, not about the existence of any additional Fermat prime. It is for the Q16 primitive frame, not an asserted equality for all larger cyclotomic fields.

## Archive routes

- [Gaussian CRT pressure origin](https://github.com/eliottcassidy2000/math/blob/8d01f47a70ac7eb8604bbcbd7fd0cc8137dd1fa3/research/nemenyi-global-integral-origin-gaussian-crt-sharp-height.md) yields a Euclidean coset bound for a *linear* pressure condition. The present nonlinear norm condition has sharp exceptional depths.
- [Two-column frame height](https://github.com/eliottcassidy2000/math/blob/db594917c98c703acb48d055f28c3e54d8cf491c/research/shtuka-classical-transport-exact-frame-height-tradeoff.md) keeps the original columns while charging height. Here one cannot remove c by allowing separate local gauges at each precision.
- [Frobenius probe fibers](https://github.com/eliottcassidy2000/math/blob/3a369c6d04722144aa3e65c51f89c98f6c51a76c/research/frobenius-probe-fibers-gram-and-fractal-tensor-budgets.md) distinguish tensor multiplication of actual coefficients from a coarse numerical summary. The Fermat packet multiplies actual coefficients, not only the local success bits. Mac Lane licenses rebracketing those products; it does not explain away the real norm floor.

## The next quaternion rung really removes the depth-three jump

With z=ζ₁₆ in Z[z], take the coefficient vector of c in degrees zero through seven to be

    (−1,−1,−1,0,−1,1,−1,−1).

Then c conj(c)=7 exactly, by reducing the product modulo z⁸+1. More explicitly all seven nonconstant negacyclic correlation coefficients vanish and the constant coefficient is the sum of seven squares. This certifies height √7 at depth three in the Q32 primitive frame, attaining the general first floor there (the same totally positive defect argument still forces H≥√(2^n−1)). The witness uses seven nonzero coefficients, not a change in the archived Q16 rank. Since 2^j+1 is the norm of 1+i·2^(j/2) for j even and of 1+i√2·2^((j−1)/2) for j odd, the factorization 2^(2j)−1=(2^j−1)(2^j+1) propagates this equality to every n=3·2^r.

The jump has not disappeared for all depths. At n=5, equality would require norm 31. Since 31≡−1 mod 16, it splits completely in the real subfield and is unramified inert in the relative quadratic extension at each real-subfield prime above it. Its valuation one forbids the norm. Both cases hold at all finite approximation depths specified by the comparison, and neither gives a rational norm of −1.

## Keeping Euler's named residue class does not raise the optimal height

[Euler's four-class calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/16b8faa0b48172ffba261a9fb6350ed4830e9ea3/research/quaternion-four-residue-frames-exact-dyadic-lift-sign.md) says the two classes of each squared sign differ by the class of ζ. Multiplication of the actual coefficient by ζ leaves its norm, all archimedean absolute values and every precision unchanged. It toggles between the two classes of that sign, so **both negative classes have exactly the same attained minimum at every precision n≥2**, at every dyadic cyclotomic rung where the negative lift exists. Indeed n≥2 fixes the sign modulo 2π, since 4 is divisible by 2π. Thus the sharp examples above never force us to discard one negative seam class in order to meet the minimum height.

At depth one the condition by itself also admits the positive classes. If one explicitly keeps a negative residue class, the exact first minimum across either negative class is √3 on every rung from Q16 onward. For a negative class the integral coefficient has norm −1 modulo 2O, so u=(c conj(c)+1)/2 is a totally positive integer in the real subfield. If H(c)<√3, every conjugate of u is strictly between zero and 2. Then every conjugate of u−1 has absolute value <1, so its integer field norm forces u−1=0. But norm one gives the positive class, a contradiction. The coefficient 1+i√2 has norm three and the negative sign modulo 2π (because 3≡−1 there), and its ζ multiple exchanges the negative classes. Both positive classes already attain height one. This explains precisely how a one-bit seam can affect the very first marked height even though retaining the remaining marked class costs nothing thereafter.
