# Variable prime support with arbitrary tower depths: a weighted Gram gate

[Shannon's fixed alphabet theorem](https://github.com/eliottcassidy2000/math/blob/2752c83a9d2cb2c5094dff6c0b9b42f67b27da08/research/shannon-erdos25-spectral-cover-multi-tower-fixed-alphabet.md) controls fractional divisor-cover distortion by the Gram norm. Its unresolved variable-support regime has a useful intermediate exact estimate: the packet alphabet can be arbitrarily large, and exponents arbitrarily deep, when the row breadth and the reciprocal mass of the alphabet are bounded. There is no need for a bounded-read block decomposition of that alphabet.

Let b_i be distinct moduli. Each has at most r distinct prime factors (not bounded exponents), all from an alphabet P with S=Σ_(p∈P)1/p<∞. For a finite packet of congruence cylinders, the actual normalized Gram matrix satisfies
```
|G_ij| ≤ gcd(b_i,b_j)/sqrt(b_i b_j)
       = product_p p^(−|a_ip−a_jp|/2).
```
Then for any fixed c with 1<c<2,
```
||G|| <= [c/(c−1)+c/(2−c)]^r
         · sum_(j=0)^r [(c/(1−c/2)) S]^j/j!.
```
In particular c=3/2 gives ||G||≤6^r sum_(j=0)^r (6S)^j/j!. The same is a bound on λ/β by the linked fractional-cover dual. For r=2 it is 36(1+6S+18S²). No coefficient is claimed sharp.

## Weighted Schur proof

Give the exponent address a the positive weight w_a=c^(Σ_p a_p)/sqrt(b_a). For any other address d the weighted Gram entry is bounded by
```
G_(a,d) w_d/w_a <= product_p c^(−(a_p−d_p)_+) (c/p)^((d_p−a_p)_+).
```
Indeed each exponent difference contributes either a backward geometric penalty (c^−1) or a forward one (c/p), rather than the symmetric p^−1/2. For the row's own support A, enlarge to all nonnegative exponents d_p independently, giving factor
```
sum_(d_p≥0) c^(−(a_p−d_p)_+) (c/p)^((d_p−a_p)_+)
 <= c/(c−1)+c/(p−c).
```
Multiply over at most r primes and bound p≥2. Outside A, an active coordinate has exponent d_p≥1 and total contribution c/(p−c); at most r such coordinates can be active. Thus summing over outside supports of size j gives their jth elementary symmetric sum, at most the jth power of their total divided by j!. That total is at most cS/(1−c/2). This overcounts the allowed addresses, so it is valid uniformly in every exponent and packet size. The positive symmetric matrix's weighted Schur bound follows, for example, applying the elementary inequality 2u_i u_j ≤ (w_j/w_i)u_i²+(w_i/w_j)u_j² in the quadratic form. Incompatible residue pairs only decrease the actual Gram; repeated modulus addresses of multiplicity at most L introduce an additional factor L.

## Why this is genuinely a distinct alphabet regime

Choose an infinite sparse prime alphabet p_j≥2^j, so S≤1 after choosing p_1≥2. On each finite packet consisting of all distinct pair products p_i^a p_j^b from the first n primes, with a,b≥1 up to any cutoff, the theorem applies with r=2 uniformly in n and the cutoff. No partition into blocks of uniformly bounded alphabet size r0 and bounded read D can hold uniformly: for any given prime p_i its n−1 different companions must be covered by blocks containing it, each containing at most r0−1 companions. Its block read is therefore at least (n−1)/(r0−1). The theorem handles the resulting dense support-sharing graph directly.

As a contrast, the symmetric fixed-alphabet product may diverge even when S is finite, since it charges p^−1/2 rather than p^−1. This weighted bound instead spends the longer exponent memory only on the row's ≤r marked primes and sums the outside primes at their reciprocal scale.

Feeding this uniform effective cover ratio into the existing stopped packet theorem supplies restricted arithmetic classes whenever its shared-core width, conditional divergence, and other packet hypotheses hold. It is not a proof of those hypotheses for every arithmetic family and does not solve #25.

Archive operations: [Galois ramification cluster precision](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) motivates separating deep repeated-prime coordinates from genuinely new prime slots; [marked Frobenius power reconstruction by prime transversals](https://github.com/eliottcassidy2000/math/commit/8dcf2f9591f1387976f1d76ebe90ce920918661e) stresses retaining the actual prime-support marks; [prime-ending braid currents and ghost axes](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) motivate conjugating the read by a directional weight before estimating its total current.
