# When local Mondrian fold branches no longer fit a genuine layout

The [all-digit fold laws](https://github.com/eliottcassidy2000/math/blob/e08eeaf504de343bdffc3b48f913fea9aafa0e2f/research/mondrian-hidden-prime-fold-complete-local-lift-law.md) and [two local branches at the published target](https://github.com/eliottcassidy2000/math/blob/1de836e6b25ae828cec3f8894f1a786706d22be5/research/mondrian-hidden-prime-folds-all-digits-and-two-local-layouts.md) describe local congruences. There is an exact and inexpensive cutoff at which no alternative local branch combination can still have a positive, nonoverlapping integer representative in the fixed published seam layout. It uses **area conservation**, not just CRT injectivity on individual coordinates.

Let k positive integer areas A_i partition the N-square, and let A=N²/k be the integer equal-area target. If A_i ≡ A modulo M for all but at most one named rectangle, the same holds for the omitted area because the sum is kA. When M≥A each A_i is at least A: A−M is nonpositive, so no positive representative below A exists. Conservation now implies every A_i=A. As a statement only about positive integer areas with a fixed sum, this cutoff is sharp for k≥2: if M<A, the areas A−M,A+M and k−2 copies of A are congruent and sum correctly. That sharpness is not a geometric existence assertion.

For the 42-piece published graph, A=44,430,229,831,680,000. At the two hidden primes p=428251 and q=807187,

    pq   =     345,678,639,937 < A,
    p²q  = 148,037,223,231,660,187 > A,
    pq²  = 279,027,304,334,827,219 > A.

Thus an integral **positive layout of the same square**, with the graph retained and with all 41 independent area readings matching modulo both primes, becomes forced to be the published layout once *either* prime is checked to **two digits** (on those same readings) and the other to one. All values then equal A by the preceding argument, and [strict convex seam uniqueness](https://github.com/eliottcassidy2000/math/blob/2eed4d4181a680e54ddd4390b7e21829d2680a89/research/mondrian-fixed-seam-uniqueness-and-complexity.md) recovers the same coordinates. This statement is an exclusion of other bounded geometric representatives at this precision, not a claim that the local second branch can already be distinguished by its first two coordinate digits.

The `same readings` condition applies to modular chart changes too. At each prime they can be expressed in any invertible local output basis of the integer zero-total area lattice, because congruence in that full basis implies congruence of its 41 original coordinates. Keeping *only* the local square flag, or matching different targets on regular coordinates, does not meet the condition. Nor does solving the polynomials with arbitrary sign or with overlaps.

## Smaller modulus with a marked real neighborhood

Suppose every internal seam moves by at most H ordinary coordinate units, keeping the exterior fixed. If rectangle i had widths W_i and heights H_i before the move, let r_i,s_i in {0,1,2} count its movable vertical and horizontal sides. Its new positive dimensions are bounded below by max(0,W_i−r_i H) and max(0,H_i−s_i H). Thus in this neighborhood it suffices that
    M > max_i [ A − max(0,W_i−r_i H) · max(0,H_i−s_i H) ].
The same one-sided conservation argument applies, as no coordinate can afford its first downward step of size M. This neighborhood test and the global positivity test may be used separately. Neither is a method for choosing the graph or a proof of P=NP.

The [shared crown budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crown-shared-high-low-shadow-budget.md) suggests enforcing the same readings before composing separate local tests; the [Ferrers cut distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-residue-crt-splits-matched-cuts.md) keeps CRT gluing separate from compatibility of a smaller common input domain; the [actual-prime stride atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-run-periodic-charge-versus-congruent-clusters.md) uses a related budget check: charge one common span instead of adding separate bounds for merely local witnesses.
