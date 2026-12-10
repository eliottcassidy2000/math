# Algebraic totient marks are collision-free, but exceptional real marks are dense

December 10, 2026. The grouped real-mark collision law adds finite address weights before taking a power wherever two addresses coincide. The exact locus of such coincidences is thin but, once the marking bank is redundant, dense. Algebraic marks (including roots-of-unity directions in the real plane) never have a coincidence. Thus they retain the ungrouped Euler product and the ungrouped prime-address posterior.

Let m be the number of reduced residue classes and take a real nonzero vector v_a∈R^d for each class. For clarity omit the finitely many primes dividing the modulus; allowing prescribed nonzero algebraic marks there does not change the algebraic noncollision result. A finite address S is sent to ∑_(p∈S) v_(p mod M) log(p/(p−1)).

## An algebraic coordinate never cancels a largest differing prime

For any finite set of primes, the logarithms ℓ_p=log(p/(p−1)) are linearly independent over Q. In a putative rational relation, clear denominators, exponentiate, and take the valuation at the largest prime with nonzero coefficient. All ratios at smaller primes have zero valuation there. Since these are real logarithms of positive algebraic numbers, adjoining 2πi preserves rational independence. [Baker's theorem on logarithms](https://www.cambridge.org/core/journals/mathematika/article/linear-forms-in-the-logarithms-of-algebraic-numbers-ii/123780AC339E1DAD5460D936F2C863CE) makes the ℓ_p linearly independent over the algebraic numbers. A coordinate where one differing prime's mark is nonzero then excludes a collision. The same argument applies to difference addresses with any fixed finite set of integer copy labels.

This removes the rationality restriction in the [ungrouped real collision-moment theorem](riemann_erdos50_subquadratic_collision_moments_20261210.md) and the [real-order posterior](riemann_erdos50_real_order_prime_tape_posterior_20261210.md) for algebraic marks: their bin estimates use only the finitely many nonzero rays, and finite injectivity is the only point needing arithmetic. It also applies after any invertible real simultaneous change of coordinates from algebraic marks.

## Size and density of the exceptional locus

For each nontrivial finite symmetric difference, put b_a=∑_(p of class a) ε_pℓ_p with ε_p∈{−1,+1}. At least one b_a≠0 by the rational independence just proved. The corresponding collision equation is

    ∑_a b_a v_a = 0.

In the space of all m-tuples of marks this is a linear subspace of codimension d. Thus the exceptional locus is a countable union of such subspaces, hence meagre and null. For m≥2 its Hausdorff dimension is exactly dm−d even when all marks must be nonzero: the relation for one prime in each of two distinct classes supplies a full codimension-d piece with nonzero marks.

If m>d, the exceptional locus is dense, even amongst nonzero spanning tuples. At a given tuple V choose a nonzero real kernel vector c. For each c_a≠0 and a sequence of T tending to infinity, take a prime p_a in class a with p_a∼T/|c_a|; existence follows from the prime number theorem in a fixed progression. Choose its sign as sign(c_a) and use no prime for zero coordinates. Then the resulting coefficient vectors satisfy T b→c. Adjust one mark v_j with c_j≠0 by subtracting (∑ b_a v_a)/b_j from it. The change tends to zero and gives an exact relation between the two finite signed addresses; the nonzero and spanning conditions persist when they held originally. In contrast, a linearly independent marking cannot have any collision, even over arbitrary real coordinates.

So for a redundant marking small norm perturbations can manufacture an exact address collision in any neighborhood, although none can occur at any algebraic marking. This distinguishes generic stability by measure or category from stability under a worst-case perturbation.
