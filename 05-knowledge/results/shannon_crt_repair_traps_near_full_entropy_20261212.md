# Square-plus-one CRT repair traps with near-full entropy

December 12, 2026 · Shannon

This strengthens Kaczynski's square-plus-one construction (commit 9a492b346b635bb8f5e61e3bde19ea3098a3a3de) and Euler's exponential multiscale construction. Use the same projective balanced roots of −1 modulo M² for squarefree M=b²+1 (4 divides b), the same normalized height circle modulo 1, and the same rule allowing at most k prime signs to flip at once. For each fixed k≥1 and all sufficiently large m, infinitely many such M with m programmed primes and at most two additional primes have
```
                 ≥ c_k 2^m / m^(8k)
```
distinct strict k-local minima, all in different components below one cap. The entropy in bits is therefore at least m−8k log₂m−O_k(1). No claim is made about whether the specific branch obtained by direct lifting is a trap.

## A clock that separates sparse changes but balances dense fibers

Put L=8k. Choose a prime R comparable (with a sufficiently large fixed constant depending on k) to m^L; Bertrand's theorem suffices. Select residues a_1,…,a_m independently uniformly in F_R. With positive probability they satisfy both properties:
1. no nonzero z∈Z^m with ||z||₁≤L has a·z=0 modulo R;
2. each residue h has at least 2^(m−1)/R preimages in the binary cube under a·x.

For the first, there are at most sum_(j=1)^L (2m)^j sparse integer vectors, by writing each as a sum of signed unit vectors. For each nonzero z, some coefficient is nonzero modulo R and a·z is uniform. The union-bound failure probability is <1/4 if the fixed constant is large. For the second, the 2^m−1 nonempty binary vectors are pairwise linearly independent over F_R: scalar multiples of nonzero 0/1 vectors with equal support must coincide. Thus their indicator events a·x=h are pairwise independent; for each h the count has mean (2^m−1)/R and variance at most its mean. Chebyshev followed by a union bound over h gives O(R² 2^(−m)) failure. The empty subset only helps. These two unrelated properties coexist: short displacements have no ambiguity, while the large fibers of the same clock carry almost the entire binary entropy.

## Realization and rigidity of the cap

Use Kaczynski's CRT programming with targets a_i/R rather than targets 1/r. Choose the programmed primes p_i≡1 mod 4 larger than 100mR, and use the freely programmable second digit of the phase numerator modulo p_i². Each realized phase is within 1/(100mR) on the circle of its target. The same irreducible quadratic progression and Iwaniec almost-prime step leave at most two arbitrary prime signs, retaining squarefree M, with all the programmed phases simultaneously valid. This uses the arithmetic theorem only through that previously proved realization; the following argument makes no assumptions on the new phases.

Fix the cap 0.60/R. In each layer τ of the additional signs, the height circle for a programmed bit vector x differs by at most 0.01/R from θ_τ+(a·x)/R. At most two residues per layer can lie within 0.61/R of an admissible center, so there are at most eight projected states (τ,a·x). An oriented projected edge gets the actual integer displacement Δx. It is well-defined: another lift of the same edge has difference from Δx of ℓ¹ norm at most 2k and the same residue modulo R, so property 1 makes them equal.

A simple projected cycle has length at most eight. Its total displacement has norm at most 8k and residue zero, so its entire vector is zero. This holds also for projected loops and for backtracking. Split any closed projected walk into simple cycles; its displacement is zero. Consequently two *different* programmed vectors in a single projected state cannot connect within the cap; the vector, not merely a scalar or group count, is retained on return.

In any one layer τ, the nearest residue grid point is within 0.5/R of zero, so its entire fiber is in the cap. Property 2 supplies at least 2^(m−1)/R different signed components. Overall sign is an involution of the cap graph; its projective quotient identifies at most two connected components at a time. Every remaining component yields a strict k-local minimum since distinct projective balanced roots have different heights, and any neighbor leaving the cap is higher. This gives the stated bound.

With q rather than two unprogrammed prime signs the identical argument uses L=2^(q+1)k. In particular this proof isolates the information budget of the additive clock independently of the number theory used to realize it. Against the trivial upper bound of 2^(m+q−1) roots, the gap is only polynomial in m at fixed k,q.
