# One balance port can change the next-digit image by a factor of 2^(m−4)

2026-12-12. Combines the [all-seed spectral derivative](fermat_wild_schur_projector_criterion_and_second_digit_obstruction_20261212.md), [Ramanujan's complementary Jordan-pair rank law](ramanujan_wild_twin_jordan_pair_next_digit_rank_20261212.md), and the [symplectic split of the marked seed](fermat_wild_twin_smooth_seed_euler_product_20261212.md). This states first higher-digit ranks for the odd-weight chart, not exact all-depth images on a resonant seed.

Fix an even number m of missing pairs. At the binary seed, split the representative space into the balance plane on e=1 and a partner f, and a symplectic space W of dimension m−2. A seed is determined by the unmarked alternating self-adjoint operator S on W and its free balance port w∈W. After quotienting by e the operator is

    T̄ = [ S   w ]
         [ 0   0 ].

Write b_(a,j) for the number of Jordan blocks of length j of S at a=0 or 1. Let d(S) be the nullity of the next-digit operator on alternating forms on W, without the port. Define L to be the smallest j≥0 with w∈im S + ker S^j. In Jordan coordinates, this is zero if the port vanishes in the zero-primary quotient W/SW, and otherwise is the largest length whose highest generator has a nonzero port coefficient. The exact lost-bit count with the mark is

    d(T̄) = d(S) + Σ_(j>L) b_(1,j).

The number of distinct next digits, with representative block and seed fixed, is thus 2^[binom(m−1,2)−d(T̄)].

**Proof.** For every k≥1 the positive power T̄^k has block row [S^k, S^(k−1)w]. The additional column changes its rank by one exactly for 1≤k≤L: on a zero Jordan block of length j, a port in its highest generator survives modulo im S^k precisely for k≤j. Contributions in im S do not matter, and on nonzero primary parts S is invertible. This rank comparison says the new zero Jordan partition inserts one length-one block if L=0, or increases one length-L block to length L+1 if L>0. All other primary blocks are unchanged. On alternating forms, the extra zero block sees only eigenvalue 1. For a pair of complementary blocks of lengths i,j, the fixed-form equation is the module homomorphism equation between cyclic nilpotent modules of lengths i,j and has dimension min(i,j). Increasing i from L to L+1 therefore increases the defect by precisely one for every partner longer than L. The insertion case is the same statement with initial length zero.

**Exact conditional distribution.** For Haar-uniform binary port (uniform in W) with S fixed, the highest-generator coefficients are independent fair bits. Thus

    P(L=0)=2^(−Σ_j b_(0,j)),
    P(L=ℓ)=2^(−Σ_(j>ℓ) b_(0,j)) (1−2^(−b_(0,ℓ)))  for ℓ≥1.

Together these formulas specify the whole derivative-rank distribution given S, not just whether the digit is smooth. The lost bits are always even: all Jordan multiplicities of S at each eigenvalue over an algebraic closure are even. For a direct reason, the cyclic span of any vector is isotropic, since ω(x,S^k x)=0 for all k by self-adjointness and the alternating condition. In a primary summand take a cyclic vector of maximal nilpotent length j and choose a second vector pairing nontrivially with its last iterate. The two cyclic spans pair perfectly: their pairing matrix is anti-triangular with that nonzero anti-diagonal. Their symplectic direct complement is invariant. Repeating removes equal-length blocks in pairs. Thus all complementary contributions to d(S) are multiples of four and the port contributes an even correction.

**Sharp swing.** If two ports on the same S give different ranks, S has a nonzero zero-primary part, hence at least two dimensions there. There can be at most m−4 blocks at eigenvalue one, bounding the change in lost bits by m−4. Equality holds with S zero on one symplectic plane and identity on all of its symplectic complement in W. When the projection of w to the zero plane is zero (probability 1/4), the port adds m−4 lost bits. In the other 3/4 of cases it adds none. At m=6 the two images have a ratio 4; the ratio grows exponentially with m. This keeps the unmarked operator, and even the characteristic polynomial of the complete seed, fixed.

**Binary replay.** Exhaust all 8 marked seeds at m=4 and all 1,024 at m=6 by taking every alternating form on W and every port. All 1,032 direct derivative ranks agree. At m=6 the lost-bit counts 0,2,4,6 occur 256,240,448,80 times respectively, agreeing with Hardy's census. This conditional rank law does not claim that every reachable first digit can be continued.
