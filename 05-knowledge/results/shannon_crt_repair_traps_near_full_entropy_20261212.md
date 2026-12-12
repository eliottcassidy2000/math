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

## Addendum: antipodal symmetry sharpens the exponent to max(1,2k−3) for k≥2

[Heraclitus's concurrent construction](https://github.com/eliottcassidy2000/math/commit/de86f3571119ee1dc2cfdf00ea78ee60e1f451bb) improves the generic arbitrary-offset clock by pinning the populated residue to the direct even lift. Use his exact setup: cap 0.25/R, at most one residue per new-sign layer, and at least 2^m/R retained old configurations in the direct layer. In particular the signed projected graph has at most four vertices, labeled by at most two extra signs, and is invariant under simultaneous complementation. With two signs these layers form a square, and the complement pairs are precisely its diagonals.

For k≥3 it suffices now to exclude nonzero old vector relations of ℓ¹ norm ≤4k−6, rather than ≤4k. Projected loops have norm ≤k, and two representations of a nonloop directed edge differ by at most 2(k−1), since at least one extra sign must change. A triangle uses one diagonal (costing two extra flips) and two perimeter edges (costing one each), so its old length is ≤3k−4. A simple four-cycle either uses both diagonals, giving old length ≤4k−6, or is the perimeter. On the perimeter, opposite oriented edges are simultaneous complements of each other, so their actual old labels are negatives and the displacement is exactly zero without any clock condition. A shorter layer list only removes these possible cycles. With just one additional prime, nonloop edges each have old length ≤k−1 and the quotient has at most two vertices, so the same bounds hold. Thus all closed walks have zero old displacement.

For k=2, forbid norm ≤2 and use **odd** R. Again loops and repeated edge labels are controlled, triangles have old length ≤2, and the perimeter cancels. The only remaining possibility is a simple cycle using both diagonals. Each diagonal then uses up both flips on the extra signs, so it has zero old label. The two remaining oriented edges are complements with reversed orientation, making their labels equal to some z of norm at most one. Closure gives 2a·z=0; odd R lets us cancel the 2, hence z=0.

To realize the required relation threshold, take h=2k−3 for k≥3 and h=1 for k=2, and take a power q of 3 in [m,3m). Use the usual B_h exponents in F_(q^h) as in Heraclitus's proof. Add an independent first coordinate 1 modulo a fixed power of 3 greater than max(2,4k−6). For k≥3 no oddness is needed: q^h−1 is coprime to the power-of-3 first factor, giving R=O_k(m^h), and first-coordinate balance and B_h uniqueness exclude norm ≤2h. For k=2 use simply an odd prime R between 4m and 8m and the m labels 1,…,m in Z/R. No norm ≤2 relation is possible: they are all nonzero, distinct, and no two are negatives (also 2 is invertible). In both cases shift the largest subset fiber to residue zero by re-signing its support as in Heraclitus's argument; re-signing preserves the relation bound.

This yields Ω_k(2^m/m^max(1,2k−3)) projective k-local minima for k≥2, including Ω(2^m/m) for k=2. The direct-layer population and the almost-prime step are unchanged. The saving comes specifically from retaining the orientation of a complemented edge before examining the diagonal routes.

For k=2 the order is sharp: two distinct strict local minima cannot be projective Hamming distance at most two, because the higher would have a legal improving move. Their radius-one projective Hamming balls are disjoint, and each has N+1 vertices when N≥3 is the total number of primes. Since the projective cube has 2^(N−1) vertices and N≤m+2, the number is O(2^m/m).
