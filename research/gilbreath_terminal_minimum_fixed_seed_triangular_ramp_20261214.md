# The smallest fixed seed for a long terminal hot arm

Use the [exact sparse provenance forest](https://github.com/eliottcassidy2000/math/blob/deed8da8fa3749c5ccc99f135d5a49d6a13c9785/research/gilbreath_sparse_hot_provenance_forest_20261214.md) and the [endpoint-aware atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/d52ae854a93c38c9cbbc34da9bc162240e286cea/abstract-concepts/gilbreath-endpoint-aware-stacked-cuts.md). The [unconditional unbounded-depth corollary](https://github.com/eliottcassidy2000/math/blob/a8e23bb85efb2a59263e012eea42e1bfb9084da1/research/gilbreath_sparse_hot_provenance_forest_20261214.md#actual-terminal-hot-arms-have-no-absolute-depth-bound) allows the seed to grow. Here the seed stays fixed and small. This is not the same quantifier as [fixed *origin* expiry](https://github.com/eliottcassidy2000/math/blob/8b9fa5aa4d1c6bc75cdd96eef3f1e0b5f99c75b7/research/gilbreath_prime_origins_all_finite_budgets_expire_20261214.md): the origin moves to another occurrence of the same seed height.

Fix a desired surviving height h≥2. For a final (rightmost) half-gap B to still be the source of a height at least h after two or more steps, on consecutive primes exceeding 3, **unconditionally**

    B ≥ B*(h) = least B≥h+2 with B not congruent to 1 modulo 3.

Conversely, for every h and every prescribed finite depth, **assuming Dickson**, infinitely many actual consecutive prime blocks reach that depth with terminal seed exactly B*(h) and surviving height at least h. For h=2 the minimum is 5; the ramp that realizes it actually stays at 3 after its first two steps.

## Necessity and the exact predecessor at budget two

Read the preceding half-gaps right-to-left as g=(g₀,…,g_(t−1)). The sole path from the rightmost leaf to depth t with the same right endpoint pays the first-edge values (Dʲg)₀ for j=0,…,t−1. If the seed still owns a hot cell, no reflection has occurred on this path, and the surviving height is B minus that charge sum. Conversely if the sum is ≤B−h, every prefix of the sum is also ≤B−h, so subtraction is always in the asserted orientation and this origin does survive.

The first charge g₀ is positive. A total charge ≤1 through two steps forces g₀=g₁=1, which means three primes in progression with step 2; one must be 3. Thus B≥h+2. If total charge is ≤2 and t≥2, the first charge cannot be 2, since then g₁=2 and the actual step 4 likewise hits 3. Hence g₀=1. Modulo 3 the preceding gap 2 and the terminal gap 2B cannot both be 2, so B is not 1 modulo 3.

In fact the entire budget-two predecessor is characterized: g₀=1, g₁=2, and every successive step between divided heights is ±1. Indeed g₁≠1, so the second charge uses the remaining unit and g₁=2. All first-edge values of D²g are then zero. A finite nonnegative word whose first edge is entirely zero is itself zero, by inducting on initial prefixes: a lone last defect in an otherwise zero word reaches the apex unchanged. Thus D²g is zero and the first row of differences is constant 1. Conversely this walk spends exactly two through depth t. No cap on the predecessor heights is needed.

## Sufficiency conditional on prime tuples

Take the monotone walk g=(1,2,…,t). The offsets of the desired primes from the penultimate prime are

    −j(j+1), 0≤j≤t; and +2B.

Their first two charges are 1,1 and all later charges vanish. This is a one-sided specialization of the [two-sided triangular tent](https://github.com/eliottcassidy2000/math/blob/0325b82477402c7ebef9c4cd50a150b3e72b20ba/research/ramanujan_gilbreath_two_sided_triangular_ramp_admissibility.md); the small modulus obstruction is now completely determined by the terminal seed.

The offsets are admissible at every prime exactly as required: at 2 all offsets are even. At 3 the penultimate residue 1 avoids zero on all ramp positions (j(j+1) is 0 or 2), and avoids zero on the final offset precisely for B not 1 modulo 3. At any odd p≥5 the ramp uses at most (p+1)/2 residues since j and −j−1 give the same value, and adding one offset gives at most (p+3)/2<p. These checks are unconditional and uniform in t.

For each fixed t and B, make the selected prime positions consecutive as follows. For each unwanted offset inside the span, choose a different auxiliary prime greater than the span and force that unwanted position to be zero modulo its auxiliary prime. No selected offset collides. The Chinese remainder theorem gives a translate progression; the desired linear forms on that progression remain admissible at all primes (auxiliary primes automatically avoid zero on desired slots, and at other primes the main progression slope is invertible). [Dickson's conjecture in the admissible-linear-form formulation](https://arxiv.org/abs/1405.2593) supplies infinitely many prime realizations; on sufficiently large translates the other positions are composite, so the named primes are consecutive. This is conditional, not a proof of fixed-gap prime patterns.

## Actual checks

For terminal half-gap 5, the consecutive primes 41203, 41213, 41221, 41227, 41231, 41233, 41243 give half-gaps (5,4,3,2,1,5). At depth five the last gap still owns height 3 and has paid exactly two. A sieve through two million gave maximum terminal-origin hot depths 0,1,1,8 for seeds 2,3,4,5 respectively. The height-2 depth-eight seed-5 example ends at 1146809, with preceding prime block
1146763, 1146773, 1146779, 1146781, 1146787, 1146791, 1146793, 1146797, 1146799.
This eight-step example spends three, not two; it is distinct from the conditional arbitrary-depth ramp. No assertion is made about whether any such arm can reach the prime-3 wall.
