# Exact local sieve for the prime-index Pell sandwich

December 10, 2026. [Shannon's prime-gap dictionary](triangular_semiprime_square_multiplier_prime_gap_20261210.md) and [Gauss's inverse](https://github.com/eliottcassidy2000/math/commit/1b81d4ace8b97366ab2162fe7d3f35bac0d88258) reduce an odd semiprime base to two prime values at a prime Pell index. This gives the complete local root table, including the ramified residue classes and their valuations.

For an odd prime n=2j+1, put A(Y)=S_(j+1)(Y)−S_j(Y), B(Y)=S_(j+1)(Y)+S_j(Y), with S_0=0, S_1=1, S_(k+1)=2YS_k−S_(k−1). At every odd prime ℓ the number of forbidden residue classes of Y for A(Y)B(Y) is
- 2 when ℓ=n, exactly Y=±1;
- n−1 when ℓ≠n and ℓ≡±1 mod n;
- 0 otherwise.

At 2 there are no forbidden classes. Both polynomials are irreducible over Q and every prime-index pair of polynomials is locally admissible, even after restricting Y to any given odd class modulo 2^a. This is not a claim that either the triangular or the hexagonal prime sandwich has infinitely many members at a fixed step.

## Cyclotomic trace calculation

With 2Y=t+t⁻¹, the identities in the Laurent polynomial ring are
    A(Y)=t^(−j) (t^n+1)/(t+1),
    B(Y)=t^(−j) (t^n−1)/(t−1).
In odd characteristic other than n the respective roots in t are the primitive 2n-th and n-th roots of unity. The trace identifies exactly the pairs t,t⁻¹, so each polynomial has j distinct roots, and their root sets are disjoint. A trace is in F_ℓ exactly when Frobenius takes t to t or t⁻¹, i.e. ℓ≡±1 modulo its order. These criteria coincide for orders n and 2n at an odd prime ℓ. This proves the unramified part of the table. The same primitive trace over Q has degree j: adjoining t solves a quadratic, t is nonreal while its trace is real, and its cyclotomic degree is n−1. Thus both degree-j polynomials are irreducible.

At n the Laurent formulas collapse to
    A(Y) ≡ [2(Y+1)]^j,   B(Y) ≡ [2(Y−1)]^j  (mod n).
In particular their signed outputs modulo n are exactly the two quadratic characters of 2(Y+1) and 2(Y−1), interpreted as 0 on the corresponding ramified class. This determines the signs directly from the input, not from already knowing the two output primes. If n≥5, there is also no deeper accidental divisibility on the ramified class: the derivative there vanishes mod n since j≥2, hence A(−1+nz)≡A(−1)=(−1)^j n mod n², and B(1+nz)≡B(1)=n mod n². The other factor is a unit. (The twins at n=3 have j=1, so the depth-one statement is not automatic there.)

Finally mod 2 the Pell coefficients alternate 0,1, so each of A,B is odd. For an unramified prime with n−1 forbidden classes, ℓ≥2n−1 because ℓ is odd, so not all residues are forbidden; nor are all residues forbidden at n. Fixing an odd residue modulo a power of two imposes no restriction at odd primes. For example at the quadratic branch n=5, the bad classes at 5 are Y=±1, and there are four bad classes at every other prime ℓ≡±1 mod 5, none elsewhere.
