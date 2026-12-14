# Consecutive-prime clusters force both residue witnesses in every fixed Gilbreath row

Let p_i be the odd primes in order, G_0(i)=(p_{i+1}−p_i)/2, and G_{d+1}(i)=|G_d(i+1)−G_d(i)|. For each **fixed** depth d≥0, **fixed** integer m≥2 (not necessarily prime), and θ>7/12 with θ<1, every interval [X,X+X^θ] for sufficiently large X contains the entire prime cones of both a cell G_d(i)≡0 mod m and a cell G_d(j)≠0 mod m. Thus within a given dyadic prime-value band no monochromatic divisibility run in that row spans more than O(X^θ) in its starting-prime coordinates; this bounds the number of consecutive indices by O(X^θ) as well. In particular, both parity colors are forced. No bound uniform in growing depth or moduli is asserted.

**Provenance.** This independently reproduces [the earlier fixed-depth nonmultiple fence for prime moduli](https://github.com/eliottcassidy2000/math/blob/ad7badc9687258e3b13419b9739f2112004eef79/research/gilbreath_prime_marker_fences_arbitrary_fixed_moduli_20261214.md) and presents the two-sided version uniformly in location for each fixed composite modulus as well. [Lagrange's growing-depth result](https://github.com/eliottcassidy2000/math/blob/1d5492655c22dcc9ca3bd39cae3d20816204a978/research/gilbreath_growing_depth_sign_independent_prime_panels_20261214.md) has the same sign-free edge mechanism and a global count through c log log N; it does not claim growing-depth local coverage.

## Consecutive monochromatic strings at short-interval scale

Use [Maynard, *Dense clusters of primes in subsets*, Theorem 3.4](https://arxiv.org/pdf/1405.2593). For a fixed unit a modulo 2m and required length R, take k from that theorem for R hits and let D be divisible by 2m and by every prime up to k. Pick shifts iD for 0≤i<k. For each other shift j in [0,(k−1)D], choose a distinct auxiliary prime ℓ_j larger than the span and not dividing D. Use CRT to choose B≡a mod D and B≡−j mod ℓ_j; set A=D∏ℓ_j. Then the k forms A n+B+iD are admissible: for primes dividing D all forms are units; for an auxiliary prime no selected shift equals the suppressed shift; for any remaining prime larger than k fewer than all residue classes are banned. For large n, every non-selected position in the window is composite and every prime from the selected shifts is congruent to a. Maynard gives at least R prime hits, hence a genuinely consecutive run of R primes in the desired residue. Apply the theorem to n in a subinterval whose image under An+B leaves space for the fixed span. Its length is asymptotic to a positive constant times X^θ, which exceeds n^(7/12+ε) for a fixed ε<θ−7/12. This works inside any fixed positive fraction of the original interval.

## Sign-free right edge

Put a monochromatic run of d+2 primes in class +1 mod 2m in the first half. Its first d+2 primes give a zero witness. Put a prime in class −1 mod 2m in the second half by the same short-interval construction. Starting from that chosen run, let p_j be the first later prime not in +1 mod 2m. The d+1 immediately preceding primes are all in +1, and p_j is still inside the interval. The cone at depth d made from these d+2 primes starts with half-gap residues 0,...,0,b, with b≠0 mod m. Under actual integer absolute differences all zero-residue cells remain zero as long as both parents have zero residue. The lone right-edge residue passes to ±b at every step, so the depth-d endpoint is nonzero mod m. No ordering of parents, no probabilistic sign law, and no field inverse was used. This is a way to directly supply the nonmultiple witness in [Littlewood's void certificate](https://github.com/eliottcassidy2000/math/blob/1773362d497869c027f80a6214a43b77cbfa077c/research/gilbreath_orthogonal_void_certificates_cramer_and_rule90_20261214.md), but on fixed-row, power-scale windows only. Packing disjoint such windows in [X,2X] guarantees ≫X^(1−θ) witnesses of each type there.

## Limits and replay

[Maynard Theorem 3.3](https://arxiv.org/pdf/1405.2593) also implies that for each fixed d,m, among cones whose first prime is ≤X there are zero-mod-m runs of length ≫log log X: take R comparable to a sufficiently small constant times log log X primes all in one class and retain their R−d−1 full cones. These are modular zeros, not necessarily integer zeros. In particular an absolute bounded-run target, even at a fixed row, is false. On the other hand all heights are bounded by the largest half-gap in their own cone. For m larger than that local maximum only actual zero can be divisible by m. These two observations distinguish proper divisibility, modular zero, and genuine zeros. Neither the Cramér bound nor the logarithmic/growing-depth uniform estimates are proved here.

Finite check: sieve odd primes through 1,000,000. In one consecutive block ending at the first differing residue, the following output is attained:

| m | depth | first prime | last prime | output |
|---|---|---|---|---|
| 2 | 12 | 241603 | 241781 | 5 |
| 3 | 10 | 406951 | 407153 | 2 |
| 5 | 5 | 776257 | 776389 | 4 |
| 6 | 5 | 180799 | 180949 | 3 |
| 9 | 3 | 74453 | 74509 | 8 |
| 15 | 3 | 642427 | 642527 | 10 |

Replay each row: take all primes in the listed interval, verify their count is d+2, verify the first d+1 all coincide mod 2m and the last differs, replace the list by consecutive half-gaps, then apply d absolute-difference steps. Also checked the sign-free implication on 39,680 synthetic inputs (m=2..33, d=0..30, 40 inputs for each pair).
