# Six exact lanes on the 19/37 ray, and the Zagier wedge correction

This extends the [prime-geometry harmonic packet](../chanpak_prime_geometry_harmonic_19_37_20261208/README.md), which constructs the center ray and rules out pumping one homogeneous run to obtain the sevenfold rail. [Chan–Pak](https://arxiv.org/abs/2308.10214) remains open; the result below closes a synchronized infinite family, not all odd targets.

## 1. The same exponent now gives p, 7p, and their legal flanks

Let p_k=1+18·2^k (k≥0), so p₀=19,p₁=37,p₂=73, and p_k need not be prime. Then for every k≥1 all six numbers

    p_k−2, p_k, p_k+2, 7p_k−2, 7p_k, 7p_k+2

are tournament Hamiltonian path totals. At k=0 the same is true except for p₀+2=21. The one-apex word 00·1^(k+1)·01 gives p_k by the earlier proof (0 means the apex wins the corresponding chain comparison).

For the other five, use a core C, s≥1 ordered spacers, then terminal z; orient the block order forward except that z wins against a specified set M of core marks. Let R_j count ordered partitions of C into a possibly empty prefix path and a nonempty path starting at j. Let B_ij count the same partitions with nonempty prefix ending at i. The exact path total is

    A + 2^s B = H(C) − Σ_(i,j∈M) B_ij + 2^s Σ_(j∈M) R_j.

For paths which end at z, the contribution is H(C), since a final spacer enters it. In any other path, z enters the second core path at a mark. The spacers choose either side of z in their inherited order. The sole prohibited assignment consists of all spacers after z when the nonempty prefix ends at another mark. This gives the correction. This extends the earlier marked terminal interface in [the 42-clock](../signed_children_42_four_levels_20261207/README.md).

| Target | Core outgoing row masks | Mark vertices (zero-based) | H(C) | overlap | B | s |
|---|---|---|---:|---:|---:|---:|
| p_k−2 | 10,12,9,0 | 0,3 | 3 | 4 | 9 | k+1 |
| p_k+2 | 58,60,57,16,32,8 | 3,4 | 9 | 6 | 18 | k |
| 7p_k−2 | 30,4,8,18,38,79,31 | 1,2 | 29 | 24 | 63 | k+1 |
| 7p_k | 6,4,8,19,39,79,31 | 1,2 | 29 | 22 | 63 | k+1 |
| 7p_k+2 | 102,4,8,19,39,78,30 | 1,2 | 57 | 48 | 126 | k |

The replay computes the three invariants and checks each row directly at several small spacer counts. The proof then covers all k. For k=0 and the upper sevenfold flank, use the ordered join of a 5-path core and a 27-path core to get 135. The unpadded core from the upper p flank actually gives 15, not 21: without a spacer, six Hamilton paths of the core end at a mark and cannot enter the terminal. This explains the failure of this particular construction at the exceptional boundary; it does not establish the known global exclusion by itself.

### A two-switch correction with exactly zero growing error

Keep the same two marks and spacers for 7p_k−2→7p_k. Only change core arcs (0,3) and (0,4). The four physical choices give

| Flip (0,3) | Flip (0,4) | A | B |
|---:|---:|---:|---:|
| 0 | 0 | 5 | 63 |
| 1 | 0 | 9 | 89 |
| 0 | 1 | 3 | 60 |
| 1 | 1 | 7 | 63 |

The intercept is additive, but the slope has mixed correction −23: the two individual slope changes +26 and −3 are exactly canceled when both switches are made. This gives an exact +2 repair at every specified height of that ray. It is a bounded two-arc change, not a guarantee of a monotone path in the intermediate heights. In particular it takes the centered prime-side heights 19 and 37 to paired sevenfold witnesses 133 and 259, with matched ±2 repairs wherever the stated endpoints are legal.

## 2. An exact one-eighth wedge, with Zagier's seam exposed

For odd m let h=(m−1)/2 and take 1≤a≤b≤h. Define W_m(t) as the number of these wedge positions whose product is ±t modulo m (t≠0, with t identified with −t). Sign changes in the two factors and interchanging factors generate the eight-element fold of the nonzero square. Interior orbits have eight points, diagonal orbits four. Let L_m(t) count ordered pairs with xy=t and Q_m(t) count diagonal entries in the wedge over ±t. Then

    W_m(t)=(L_m(t)+2Q_m(t))/4,
    L_m(t)=Σ_(d|gcd(m,t)) d·φ(m/d),
    Q_m(t)=(#{x:x²=t}+#{x:x²=−t})/2.

For L, group the first factor by gcd d with m and solve the linear equation for the second. The first equality counts the eight interior points and four diagonal points, with 2L_m(t) total before folding. For prime p and p≡3 mod4, each antipodal target has Q=1: exactly one of ±t is a square. Thus W_p is the constant (p+1)/4. For p≡1 mod4, χ descends to F_p^*/{±1} and

    W_p(t)=(p+1)/4 + χ(t)/2.

Thus this multiplicative Fourier signal has exactly two modes: the mean and the quadratic character (only the mean in the skew case). In particular at 7,11,19 the counts are uniformly 2,3,5. At 37 the two values are 9 and 10 with nine antipodal addresses each. At 21 the composite multiplicative character remembers mismatched local square signs; wedge counts have inventory 3 three times, 4 three times, 7 once, and 8 three times, rather than a flat prime model.

This is the precise Zagier analogy: a quotient that seems to divide by eight has a fixed locus of a swap, and that locus is the entire nonconstant harmonic. Zagier's two-involution proof itself has a concrete seven-state alternating path at p=37:
    
    (1,1,9) — (1,9,1) — (3,1,7) — (3,7,1) —
    (5,1,3) — (5,3,1) — (1,3,3).

The endpoints are the two different fixed points. The side parameter 3 yields 37=1+4·3², while 19=1+2·3² lies on the preceding dyadic norm ray. See [the formal Zagier proof](https://leanprover-community.github.io/mathlib4_docs/Archive/ZagierTwoSquares.html). This is not a claim that Zagier's involution is the sign/swap action on modular multipliers.

Trying to turn the wedge count into H=2W+1 without recording the diagonal mode cannot work uniformly. At 37 its two branches give 19 and 21, and 21 is forbidden. At 13 the two branches give 7 and 9, and 7 is forbidden. Even the flat prime 11 gives 7. Those are exact obstructions to that proposed readout, not exceptions to Fourier uniformity.

## 3. Targeting the full theorem now

There is also an obstruction to insisting on full p-fold symmetry. If a tournament has an automorphism of prime order p, one strong component contains a p-cycle of vertices, since the ordered strong components cannot be permuted. That component alone has at least 5^((p−1)/3) paths by [Busch](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf). Ordered strong components multiply their path counts. For p≥11 this already exceeds 7p. Thus no p or 7p witness at those primes can be a globally p-symmetric board. A prime-field construction has to attach arithmetic contacts asymmetrically, as the phase-preserving two-switch construction above does.

The existing prime-ray note uses 19 and 37 as the disjoint bad-exponent classes of densities 1/18 and 1/36, summing to 1/12. That is the same reciprocal account as the two simplex slots, now an actual frequency of misses rather than an equivalence of categories. On rank slots 2,3,6, complementary binary lanes of densities 1/2,1/3,1/6 can carry every bit once; the prime-field tools must realize the joint readout at a prescribed baseline. The six rays here have only logarithmically many absolute values below X. Their physical realization improves the two-rail construction but does not fill arbitrary target heights.

A more precise interface test follows from the marked core formula. If independent switch channels change the incidence vector of M by signed vectors u_j, then the growing slope is linear in the changes while the intercept has pair coefficient −u_iᵀ(B+Bᵀ)u_j (here B is the overlap matrix, not the scalar slope). The latter must vanish, or be explicitly canceled, before treating physical channels as independent harmonic sources. The paired swaps above give a worked example of a cancellation on the *slope* in a changing core, not a justification for assuming zero interactions in general. A route to a proof is to exhibit three marked families with this cross-interface test and with joint Fourier coverage on an alias-free address interval. Checking each marginal alone would repeat the 37 diagonal mistake.

For the twin-prime comparison, the dyadic candidates 2,4,8 have flanks (1,3),(3,5),(7,9); only 4 is an actual twin center. For the p_k ray, the right neighbor p_k+2 is always divisible by 3. The left midpoint p_k−1 is 18 at k=0 (17,19 passes) and 36 at k=1 (35,37 fails), even though both central Hamiltonian path counts and both sevenfold partners exist. The arithmetic primality gate and the physical tournament selector are therefore separate constraints that can be checked against each other.
