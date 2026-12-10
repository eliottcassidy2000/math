# Fixed multiplier 3/4 realizes hard trace windows on coprime moduli

**Status: PROVED**, for arbitrary pairwise coprime integer moduli (including composite ones). This is complementary to [prime-field hardness with an input multiplier](riemann_prime_field_trace_window_hardness_20261210.md). The combination of fixed multiplier and prime-only moduli is not proved.

Set a=3/4 once and for all. Given pairwise coprime odd integers M_i coprime to 3, and at most two trace residues W_i modulo each M_i, ask whether some common t has a^t+a^(-t) in W_i mod M_i. This decision problem is NP-complete. The hard instances have a bipartite effective period-overlap graph of maximum degree three, even though their spatial moduli are pairwise coprime.

## A factorization-free cyclotomic clock

For d>1 put C_d=4^phi(d) Phi_d(3/4), the homogeneous cyclotomic value at (3,4), and let M_d be C_d with every prime dividing d stripped out to its full multiplicity. Equivalently C_d is the d-th homogeneous cyclotomic factor of 4^d-3^d (the cyclotomic factors for d>1 are reciprocal). Every modulus is coprime to 6 because it divides 4^d-3^d.

For any p|M_d, the polynomial X^d-1 is squarefree mod p, since p does not divide d. Its cyclotomic factors therefore have disjoint roots mod p. Since 3/4 vanishes at the d-th cyclotomic factor, it has exact order d in F_p. Also M_d>1: [Zsigmondy's primitive-divisor theorem](https://doi.org/10.1007/BF01692444) gives a prime divisor of 4^d-3^d of order d for all d>1 (neither exceptional case applies). That prime divides C_d, and cannot divide d since d divides p-1, so it survives stripping.

Now the full trace fiber over M_d is still exactly one reciprocal pair:
`a^t+a^(-t) = a^r+a^(-r) (mod M_d)  iff  t = ±r (mod d).`
Necessity follows by projecting to *any one* p|M_d and using the field identity. Sufficiency follows directly from a^d=1 mod M_d. Thus the familiar ability to choose different roots at different factors of a composite modulus does not produce additional elapsed times here. Each factor reads the same full d, not an independently reversible piece. For distinct d and e the moduli M_d and M_e are coprime because a single prime cannot see two different exact orders of 3/4.

One need not find a primitive prime computationally. Calculate C_d via the recursive factorization of 4^n-3^n into the homogeneous factors, starting at n=1 where the factor is 1, and strip using just the prime factors of d. For polynomially bounded d this is deterministic polynomial time: all 4^n-3^n for n<=d have O(d) bits, divisor enumeration and factoring d by trial division cost polynomial in d, and modular exponentiation builds the requested traces. The field factor is a proof witness, not part of the output.

## Apply the clock

Use the bounded-degree two-window construction of the [prime-field note](riemann_prime_field_trace_window_hardness_20261210.md), stopping once the polynomially bounded periods D_i and phase representatives r_(i,0),r_(i,1) have been produced. The private factor at each vertex makes the D_i distinct. Replace a clock of period d=D_i by M_d and each phase pair by its trace residue. The equivalence above preserves all accepted elapsed times. The input and reduction are polynomial, and membership in NP follows by checking modular powers at a time less than the product of the moduli (the common period cannot exceed that product).

**Finite check.** For d=3 and d=5, the carriers are 37 and 781=11*71. Both factors of the latter have multiplier order 5. For d=3 and d=9, the unstripped power-difference moduli share a factor of 37, but the carriers 37 and 6553 are coprime. The d=9 carrier needs no factorization: `C_9=4^6+4^3*3^3+3^6`, and the primitive-factor argument applies directly.

**Boundary.** Selecting a single prime factor per carrier would give a mathematical prime-only realization, but the proof supplies no deterministic polynomial-time method to extract those factors. The prime-field result instead makes the multiplier part of the input to avoid that extraction.
