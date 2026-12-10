# Refining the Haar tree makes the integer image arbitrarily sparse

December 10, 2026. [Shannon's shifted-cube example](https://github.com/eliottcassidy2000/math/blob/ff69c37608bd8fee0520d76992d2f25300529e2c/05-knowledge/results/shifted_cubes_everywhere_local_global_density_gap_20261210.md) separates exact local coverage from global density. The [critical-budget prefix rule](harmonic_exact_null_bands_all_shifted_monomials_20261210.md) lets us make that separation arbitrarily large while preserving every congruence and the Haar law at 3.

Start with the three leaves (e,b)=(3,0),(3,1),(3,2). Keep the first two fixed forever, and perform r≥1 refinements on the other subtree; a refinement replaces (e,b) by (3e,b),(3e,b+e),(3e,b+2e). For the resulting polynomial F=Σ 3^b x_(e,b)^e:
1. F on independent Haar inputs in Z_3 is exactly Haar.
2. F on nonnegative integers is onto modulo every positive integer.
3. Its nonnegative integer image has upper natural density at most 3^(−r−1). The same bound is uniform in every 3-adic residue class modulo q=3^j with q=o(X^(1/E)), where E is the largest leaf exponent and the board is fixed.

Thus for every ε>0 a fixed everywhere locally surjective polynomial of this form has global upper image density below ε, even in mesoscopic 3-adic classes. This is an obstruction to treating local regularity, exact Haar, or the ability to decode a target as a global positive representation theorem.

## All primes, not just the Haar prime

At 3 the full prefix code gives the exact Haar law, hence hits each residue. At any other prime all coefficients and all derivative exponents are units. For ℓ=2,5 take the second input equal to one and solve for the first by the cubing permutation; the second derivative coordinate is nonzero. At ℓ=7 every exponent is a power of three, so every single-slot image has three residues. Fix any one input to one. The remaining at least four slots have full sumset by Cauchy–Davenport, so the fixed coordinate is a nonzero regular witness.

For ℓ≥11 choose any third slot at ±1 and put the remaining later slots zero; the two choices of its value are distinct, so use the one for which the required residual target B is nonzero. The projective cubic U³+3V³=B W³ is then smooth. Its Hasse lower bound ℓ+1−2√ℓ exceeds three, the maximum number of points at infinity. Thus it supplies an affine solution, and the fixed third slot is already a unit-derivative witness. In all cases with ℓ≠3 Hensel lifts to all prime powers. CRT and nonnegative representatives give surjectivity for every integer modulus.

## The volume shrinks by a whole factor at every split

The critical budget Σ 1/e=1 is unchanged by a refinement. The other sum changes as
    Σ_(j=0)^2 (b+j e)/(3e) − b/e = 1.
It begins at one, so Σ b/e=r+1. By the positive orthant Dirichlet integral, the region Σ 3^b x^e≤X, x≥0, has volume C X with
    C = 3^(−Σ b/e) · Π Γ(1+1/e)/Γ(1+Σ 1/e)
      = 3^(−r−1) Π Γ(1+1/e) ≤ 3^(−r−1).
For the last inequality use log-convexity of Γ between 1 and 2, where both endpoint values equal one. The nonnegative lattice point count is C X+o(X) by anisotropic Riemann sums, and each hit target consumes at least one such point.

For the uniform statement, let s be the number of leaves. Exact Haar says there are exactly q^(s−1) admissible source residue vectors above any fixed target mod q. In the anisotropic scaled coordinates x_i/X^(1/e_i), a lattice cell based on one source residue vector has mesh q/X^(1/e_i) in coordinate i and total volume q^s/X. Every cell counted lies in the original scaled positive region thickened by at most max_i q/X^(1/e_i) in each coordinate. That maximum is o(1); the region is bounded with boundary of volume zero, so its thickening has volume C+o(1), uniformly over shifts and target residues. Multiplying the upper cell count by q^(s−1) gives at most (C+o(1))X/q representations, hence at most that many hits. The obstruction is the real positive volume; it leaves no local congruence trace.
