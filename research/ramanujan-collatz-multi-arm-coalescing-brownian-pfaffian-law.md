# Multi-arm Plasma companion limit: coalescing Brownian motion and exact Pfaffian interval probabilities

2026-12-25. This strengthens the [Gaussian crossover and interval-fiber theorem](https://github.com/eliottcassidy2000/math/commit/6da94364e24ead30b9d78317bb241a7f693beb2f) and [Maxwell root-fiber limit](https://github.com/eliottcassidy2000/math/commit/2669666b253e32734442f528c7aedd5287b6af41). It uses not merely the final probability estimate in the pinned Plasma T2, but the actual [move-clock lemma, variance, and small-gap restart proof](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/two_paths_common_bits.tex), specifically the labels two_paths_common_bits_clock, two_paths_common_bits_variance and eng_pair_lemma. The source's two-track proof supplies a *pairwise predictable covariance clock*, enough to identify the full finite collection of tracks by a martingale argument. No independence of the initial shared Haar bits is assumed.

## Theorem
Let r_h be dyadic with |r_h| bounded and let T_h be the order of 3 modulo its reduced denominator (T_h=1 for integers). For each h select a fixed finite number k of integer indices i_{h,j} such that −i_{h,j} T_h/√h→x_j with x_1<...<x_k. For one common Haar X in Z_2 set

    Y_j=r_h+3^(−i_{h,j} T_h)(X−r_h).
    P_j(s)=−i_{h,j} T_h + J_s(Y_j).
    B_j^h(t)=(P_j(floor(ht))−floor(ht)/2)/√h.

Take linear interpolation between the displayed mesh values. On every bounded time interval, the vector converges in distribution in continuous path space to coalescing Brownian motions started at x_j with variance parameter 1/4 per arm: independent until any meeting, thereafter the meeting arms are identified and share one motion. At any fixed positive time the equivalence relation of *literal adjusted coalescence* in the discrete companion bank converges to the partition into coincident Brownian arms. In particular this gives all finite multipoint temporal readings, not only the size of a typical endpoint fiber.

### 1. Pair clock from the pinned proof
Give the two arms their order by initial adjusted count. Their starting upper-minus-3^g-times-lower intercept is (1−3^g)r_h, an ordinary integer because g is a multiple of T_h. The normalized initial real height |I|/(1+3^g) is bounded by |r_h|. Each initial gap g is asymptotic to a positive multiple of √h. The pinned source clock lemma therefore applies with b=h, any fixed horizon H, and a sufficiently large constant C. For each pair its gap D=P_j−P_i has unit symmetric moves at unequal parities, with move count Q(s). If u is first entry into |D|≤h^0.3, the lemma gives

    sup_{s≤u∧Hh}|Q(s)−s/2|=o_P(h).

Let τ be the first literal adjusted coalescence. For every pair, the normalized intercept square root Γ has uniform expectation at all times by the source drift bound E(Γ_next|past)≤κΓ+1, κ<1. Markov and union over ≤Hh steps show Γ≤h^10 throughout with probability 1−o(1). At u≤Hh on this good prefix, T2 restarts with gap ≤h^0.3, integral intercept (preserved by the source transition), and log(2+Γ²)=O(log h). Its failure probability after ε h fresh bits is O((h^0.3+√log h+1)/√(ε h))=o(1). The conditional application is to the actual stopping prefix, not a conditioning on the future. Thus min(τ,Hh)−min(u,Hh)=o_P(h) for every fixed H; τ≥u for all sufficiently large h. One may allow continuation beyond Hh to apply the restart.

After τ all parities of this pair agree, so there are no more moves. Between u and τ there are at most τ−u moves, one per bit. It follows *uniformly in t∈[0,H]* that

    Q(floor(ht))/h = (1/2) min(t,τ/h)+o_P(1).             (1)

Since the collection has fixed size, every pair estimate holds simultaneously. This does not assume they are independent.

### 2. Covariance clocks and tightness
All next parities are individually fair conditional on the common revealed prefix, since the unit coefficient of the unread dyadic bits on each arm is odd. Therefore the centered adjusted count vector is a martingale, with increments of each coordinate ±1/(2√h). Its predictable quadratic variation per coordinate is t/4 up to rounding. For a pair, the product of the centered parity increments is +1/4 if parities agree and −1/4 if they differ. Which case occurs is known from the prefix, as in the source pair transition. Hence the exact predictable cross bracket is

    <B_i^h,B_j^h>(floor(ht)/h) = floor(ht)/(4h) − Q_ij(floor(ht))/(2h).

Together with (1) this is (t−τ_ij/h)_+/4+o_P(1). In particular the common-bit dependence has zero integrated covariance before a collision, and perfect covariance after it.

For completeness, bounded martingale jumps give fourth-moment bounds C((s−t)^2+h^−2) on mesh increments (expand the fourth power conditionally or use the martingale fourth-moment inequality). They give tightness of the linearly interpolated vector on compact time intervals; the predictable bracket processes are uniformly Lipschitz up to rounding. Pass to a joint subsequential limit of the vector, brackets, and truncated coalescence times θ_ij=min(τ_ij/h,H). Martingale and martingale-product identities pass to the limit by uniform integrability of the increments and their products. Use the adapted joint filtration of paths and bracket processes, not a filtration that reveals the future θ variables at time zero. The limiting continuous martingales satisfy

    <B_i>_t=t/4,  <B_i,B_j>_t=(t−θ_ij)_+/4  (t≤H).

The truncated coalescence times are determined by these bracket processes (first increase of the off-diagonal bracket, censored at H).

### 3. Identify the times and the process
For initially ordered i<j, the difference B_j^h−B_i^h is nonnegative up to u_ij/h (the gap cannot jump across the small positive threshold), and is exactly zero after τ_ij/h. The time interval between these tends to zero in probability; tightness and uniform continuity in probability control its maximum oscillation. Thus the limiting ordered difference is a nonnegative continuous martingale, and is zero at and after θ_ij if θ_ij<H. Its bracket is (1/2)min(t,θ_ij). A nonnegative continuous martingale that hits zero remains zero thereafter (optional stopping and nonnegativity); it cannot have hit zero strictly before θ_ij while continuing to accumulate the stated positive bracket. Thus θ_ij is its first zero time, truncated at H. Equivalently it is the hitting time of zero for a Brownian difference of variance parameter 1/2, which has a continuous law on positive times.

Before the first collision all coordinates have diagonal brackets t/4 and zero off-diagonal brackets. The multidimensional Lévy martingale characterization identifies their joint law up to the first collision as independent Brownian motions of variance 1/4 up to their first meeting (one can append independent Brownian increments after the stopped time when applying the characterization). At that stopping time all coordinates that have met remain identical. Take one representative per surviving block. Conditional on the past at the meeting time, the same stopped martingale characterization gives independent Brownian increments for these representatives up to the next collision because their cross brackets have not yet begun to increase. Iterate at most k−1 merges. This gives a unique law for every subsequential limit, proving process convergence. The discrete partition convergence at any predetermined t>0 follows from τ/h→θ and the absence of atoms at that t.

This also settles asymptotic simultaneous-shore effects: neither independent pair events nor a mere histogram of pair coalescence times describes the partition. The entire finite-index process has a named coalescing flow.

## 4. Exact multi-interval law in the limit
Let 2m starting positions z_1<...<z_(2m) be selected. The probability that *each* of the m consecutive pairs (1,2),(3,4),... has coalesced by t is

    Pf(A),  A_ij=erfc((z_j−z_i)/√t) for i<j, A_ji=−A_ij.

In particular, for four positions,

    P(12 joined AND 34 joined)=F_12 F_34 − F_13 F_24 + F_14 F_23.

Here F_ij uses the actual separation, not just gaps with the same empirical histogram. Adjacent products can be correlated through intermediate collisions. This is the standard Pfaffian heat-equation mechanism, with a short direct proof: in the strictly ordered chamber the independent coordinates have generator (1/8)Σ ∂²/∂z_i². Each two-position factor F solves the corresponding two-variable heat equation (reflection for Brownian difference of variance parameter 1/2). In every Pfaffian term the pairs are disjoint, so the full product solves the 2m-variable equation. The initial value is zero at distinct positions. On the collision boundary z_i=z_(i+1), the two corresponding Pfaffian rows have identical entries to all other sites, and their mutual entry is one. Subtract the adjacent row and column to reduce the Pfaffian to that with these two indices removed, with positive sign because the indices were adjacent. The actual probability has the same boundary: if the initially specified mates collide, that condition is already met; if adjacent sites belonging to two different prescribed pairs collide, both outer mates must now meet each other, and the two duplicate middle positions can be removed. All other pair conditions remain unchanged. Induction on m and the stopped Brownian representation (apply Itô to the bounded candidate before the first boundary, then let the residual time tend to zero) give uniqueness. Triple boundary coincidences can be obtained by repeated adjacent deletion. Thus no appeal to a conjectured pairwise independence approximation is necessary.

The Pfaffian formula determines all joint absence-of-boundary probabilities on a finite collection of disjoint intervals; inclusion–exclusion then gives the joint cut distribution. For example at equal spacing a, t=1,
    P(12 and 34 joined)=erfc(a)^2−erfc(2a)^2+erfc(3a)erfc(a).
The correction is generally nonzero. This is the continuum limit of the formal companion equivalence, not a statement that the finite discrete classes are literally intervals. Its precise correspondence to a marked deletion deck is that individual pair projections are inadequate for joint cut recovery, whereas the boundary gluing recursion retains the exact pair names. Compare the archived [marked deletion-deck rank](https://github.com/eliottcassidy2000/math/commit/157ded17f94464bbb52c5f1015921d1cc54dce42) and [mean vs extremal gap distinction](https://github.com/eliottcassidy2000/math/commit/0be63cfa6bd5b8628b9d816a9e2390bce6a2f2b0). The latter explicitly warns that a limiting mean does not price an extremal event.

## Scope and next decisive test
For microscopic original T_h=o(√h) the process limit concerns sampled indices separated on the diffusive scale; it does not bound the probability of a rare tiny discrete fiber. In particular it does not establish uniform integrability of √h/(T_h L_h), which would be needed to prove the sharp fixed-phase minimum-mass coefficient 2/√π. It also does not estimate the true stationary real–ternary isotropic grid, where even equal formal endpoints can have different suffix scales. Ordinary integer Collatz remains open.
