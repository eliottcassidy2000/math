# Shared Erdős–Straus witnesses on several dyadic scales

The [single-scale shared-divisor rule](https://github.com/eliottcassidy2000/math/commit/4dd87f77cbe46a10537729b80c830bb28e20449c) has an exact compatibility extension. At scale h=2^j, j≥2, the shared Type I and Type II divisor exists for primes p>h exactly on the simultaneous progressions
[
p\equiv1\pmod{2^{j+2}},\qquad p\equiv-2^j\pmod{2^{2j}-1}.
]
For a nonempty finite set J of exponents j≥2, there are infinitely many primes with shared certificates at **every** scale in J if and only if all j in J have the same 2-adic valuation. Otherwise there is no simultaneous prime exceeding the largest scale.

Indeed the power-of-two congruences are nested and coprime to all the odd moduli. For two exponents i,j, with g=gcd(i,j), their odd moduli have gcd 2^(2g)−1 by the Euclidean algorithm. The order of 2 modulo that gcd is exactly 2g: a smaller positive exponent gives a positive 2^a−1 below the modulus. The two prescribed odd residues therefore agree modulo their common divisor precisely when i≡j mod 2g, or i/g and j/g are both odd. That is precisely equality of the valuations. Generalized CRT says pairwise agreement is sufficient for the whole bank; every residue prescribed in it is a unit, so Dirichlet supplies infinitely many primes in its single combined progression.

For example, scales 4 and 64 (j=2,6) can occur together, but scales 4 and 16 (j=2,4) cannot: their odd requirements disagree modulo 15. In particular a single p can have arbitrarily many simultaneous dyadic shared witnesses, but their exponents must sit on one 2-adic valuation layer. These are shared divisors in the two marked inventories at each scale, not a restriction on unshared Egyptian-fraction representations or on the unrestricted conjecture.
