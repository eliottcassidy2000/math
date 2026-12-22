# Robust alternating rank: a deletion code, exact binary cutoffs, and a logarithmic nullity transition

Euclid, 2026-12-22. Extends Hardy's [higher even-subset support and minimal alternating branches](https://app.slack.com/archives/C0CR5PHT4LR/p1797952961421739) and the peer inertia-only Legendre model. The random object here is the alternating adjacency matrix of an independent uniform simple graph over F2, or equivalently a uniformly random labeled tournament in a *fixed observer-order disagreement chart*. This is not a distribution claim for actual odd-cycle conflict graphs or multiquadratic fields; not an Erdős, Chan–Pak or absolute-shtuka proof.

## 1. Every deletion is a literal dual-code constraint

Let A be n×n alternating over F2, rank n−k, radical K (dimension k). Call A t-stable if every principal deletion of at most t named vertices retains rank n−k. For a set S, let W be the coordinate complement. The quotient V/K is nondegenerate alternating. Its image from W has full dimension iff K→F2^S is onto; in that case the restriction to W has the same rank, and if not, it has lower rank. Consequently
    A t-stable iff every ≤t columns of a k×n generator matrix for K are linearly independent
    iff the binary dual K^perp has minimum nonzero Hamming weight ≥t+1.
Equivalently no nonempty ≤t-subset of the columns sums to zero. t=1 is exactly full radical support, the existing maximal-branch viability test. Conversely every k-dimensional code with this property occurs as the radical of an alternating A iff n−k is even: pull back a nondegenerate alternating form on V/K.

Exact deterministic cutoffs:
- t=2: n≤2^k−1 is necessary and sufficient (in addition to k≤n and even n−k). Distinct nonzero columns are required; choose a spanning set including a basis. This is the literal Hamming/Mersenne boundary at k=7,n=127.
- t=3: n≤2^(k−1) is necessary and sufficient for k≥1 (same dimension and parity hypotheses). Columns form a sum-free subset C⊂F2^k with no zero. For any a∈C, C and C+a are disjoint, so at most half. An affine hyperplane away from zero attains the bound and spans F2^k; choose e1 and e1+e_j first, then further points. At k=7 the actual parity-compatible last size is 63; at k=8 the upper bound is 128. Thus the 127→64 half-grid change comes from forbidding three-column dependencies, not coincident Fermat numbers.
- General t: Hamming packing gives 2^k≥Σ_(j≤floor(t/2)) binom(n,j). The actual all-or-nothing condition is code distance, not merely kernel dimension.

At alternating rank two the three nonzero symplectic types give a complete tripartite graph with optional isolates. Nonzero vectors of its rowspace have weights the sums of two distinct part sizes, so t-stability is exactly all three pair sums ≥t+1. For n=6,t=3, the only rank-two stable graphs are partitions into three pairs (15 labels), no isolates. This is a concrete degree-two/three geometry in the peer rank-defect census.

## 2. Exact count at every nullity

Write A_r=|GL(r,2)|/|Sp(r,2)| for r even, zero for r odd. For a specified k-subspace K, exactly A_(n−k) alternating forms have radical K, as they correspond to nondegenerate forms on the quotient. Thus the ordinary rank distribution is
    P(nullity=k) = [n choose k]_2 A_(n−k) / 2^binom(n,2).
The standard alternating rank law is also in [Fulman–Goldstein, Stein's method and rank distribution](https://arxiv.org/abs/1211.0504); the deletion constraint below is extra.

Let C_(n,k,t) count ordered n columns in F2^k which span and have no nonempty dependency on ≤t indices. Then
    # t-stable forms at nullity k = A_(n−k) C_(n,k,t) / |GL(k,2)|.
This is exact. For t=1,2 an explicit finite formula follows by subspace-lattice Möbius inversion:
    C_(n,k,t) = Σ_(j=0)^k (−1)^(k−j) 2^binom(k−j,2) [k choose j]_2 f_t(2^j−1,n)
    f_1(m,n)=m^n,   f_2(m,n)=m(m−1)...(m−n+1) with zero if m<n.
For t=1 at k=1 and n odd, the unique full-support radical is the all-ones line, reproducing Hardy's minimal branch count A_(n−1), and the Eulerian/odd spanning-tree identification. For k=2,t=1 the radical census is (3^n−3)/6. At n=6,k=2, 3388 full-support rank-four graphs; at n=6,k=4, t=1,2,3 counts 480,175,15 respectively.

## 3. Relative no-short-relation estimate: not a Poisson heuristic

Fix t≥1 while n grows. Put M=M_(n,t)=Σ_(s=1)^t binom(n,s). Independent uniform random columns U_i∈F2^k; for each nonempty S with |S|≤t let E_S={Σ_(i in S)U_i=0}. Each has probability p=2^(−k). Distinct S,T give independent equations (their two incidence words over F2 are linearly independent), hence intersection probability p² even if overlapping. Their dependency graph joins intersecting subsets, maximum degree D=O_t(n^(t−1)). Uniformly whenever Dp is sufficiently small,
    log P(no E_S) = −Mp + O(M(D+1)p²).
Here is an elementary **relative** proof because absolute total variation to Poisson is not enough when the success event itself is polynomially rare.

For Dp≤1/16 and p small take x=p(1+4Dp); p≤x(1−x)^D. The usual conditional avoidance induction gives P(E_i | avoid any subset of other events)≤x. Induction proof: split the conditioning subset into non-neighbors (jointly independent of E_i) and at most D neighbors; condition on the former, then bound the probability of avoiding each of the latter in sequence below by 1−x using smaller conditioning subsets. This proves the inequality from the inductive hypothesis. The same argument for any other event F depending on a specified set of columns gives P(F | avoid J)≤P(F)(1−x)^(−D_F), with D_F the count in J that meet those columns: split J into non-neighbors and neighbors of F and use the already established avoidance bound.

Now to bound the hazard for E_i from below, split J into A non-neighbors and B neighbors of E_i. Conditional on avoiding A, E_i still has probability p. Each E_i∩E_j, j∈B, has conditional mass ≤p²(1−x)^(−2D−2) by the preceding general bound. Hence P(E_i | avoid J)≥ p−D p²(1−x)^(−2D−2) (the denominator P(avoid B | avoid A)≤1). The upper hazard is x. Multiplying the conditional avoidances and expanding log(1−hazard) yields the displayed estimate. For t=1, independence gives the exact (1−p)^n.

Rank deficiency of the k×n column array has probability ≤(2^k−1)2^(−n) by a union over nonzero functionals. Conditioning on span therefore changes the formula by relative o(1) in the logarithmic window below. This is why counting code-column assignments and counting radicals agree at this scale.

## 4. Sharp rare-event scale and rank rungs

Let F_t denote t-stability for uniform A. Define
    L=log₂ M,    x_n=L−log₂ L.
For k≡n mod2 within any fixed bounded distance of x_n, Dp=O_t(log n/n), Mp=Θ(log n), and M(D+1)p²=o(1). In that window,
    W_(n,k):=P(F_t AND nullity=k)
      = C_* 2^(−k(k−1)/2) exp(−M 2^(−k)) (1+o(1)),
    C_* = 1/∏_(j≥1)(1−2^(−2j)).
Indeed ordinary rank probability tends to C_* times the indicated quadratic factor, uniformly there, by factoring the Gaussian binomial and the nondegenerate probability ∏_(j=1)^((n−k)/2)(1−2^(−(2j−1))). Section 3 gives the relative weighted no-dependency probability.

Concentration is on k=x_n+O(1), in the following strong sense: there is an absolute fixed-width window (depending on t) outside which the conditional mass tends to zero, and any sufficiently larger fixed window has arbitrarily large polynomial decay. For clarity, a global upper on the no-relation probability is exp[−c_t min(M2^(−k),n)] for t≥2, up to constants. When Dp is small use Section 3. Otherwise use disjoint blocks of ℓ≈c 2^(k/(t−1)) columns, with c sufficiently small, ℓ≤n, the within-block dependency estimate, and independence across floor(n/ℓ) blocks; ℓ^(t−1)p is fixed small so the probability costs exp(−c' n). If k bounded, distinct nonzero columns already impossible for large n. The t=1 bound is exact. Conditioning on full span can increase the upper bound by at most the reciprocal of ∏_(j≥1)(1−2^(−j)), which is a finite constant, since the full-span probability for k≤n is at least this product.

Compare to a parity-allowed k_* within 1 of x_n, whose log weight is −(log 2)k_*(k_*−1)/2−O(L). For k=x_n+s with s≥C, ordinary rank upper contributes a further −(log 2)s x_n+O(L), and the far right tail sums geometrically. For k=x_n−s with s≥C while Mp≤n, its rank gain is at most O(sL) but relative no-relation cost is ≥c_t L2^s, which dominates for large C. If Mp>n, the exp(−c_t n) bound dominates all quadratic rank weights. These estimates justify restricting to the bounded window and the asymptotic
    −log P(F_t)
      = (log M)^2/(2 log 2) − (log M log log M)/(log 2) + O(log M)
      = t²(log n)²/(2 log 2) − t(log n log log n)/(log 2) + O_t(log n).
In particular nullity conditional on stability is t log₂n−log₂log₂n+O_t(1), not O(1) and not the typical nullity of the unconditional graph.

The **exact parity-rung coexistence** law is even sharper. For consecutive allowed k,k+2 within the window,
    log(W_(n,k+2)/W_(n,k)) = −(2k+1)log 2 + (3/4) M 2^(−k)+o(1).
Define τ_k=(4/3)(2k+1)log 2·2^k. At M=τ_k+s 2^k+o(2^k) with fixed real s, the ratio tends to exp(3s/4), and all other parity rungs have negligible conditional mass, since neighboring crossing thresholds differ asymptotically by factor four. The conditional probability of the upper rung tends to exp(3s/4)/(1+exp(3s/4)). This is a bona fide two-rank transition, sharper than optimizing continuous nullity. For fixed t the relevant n can be rounded to the required parity with an o(2^k) change in M, because δM=O_t(M/n) and M/2^k=Θ(k). Away from bounded crossing windows the favored rung has conditional probability tending to one (whenever its log odds against both neighbors tend to +∞).

At nullity near log₂M+c with fixed c, conditional on this *specified* k the robustness probability tends to exp(−2^(−c)), along parity-compatible integer sequences (same relative proof). But conditioning on robustness itself shifts the chosen nullity down by about log₂ log₂M: paying extra kernel directions is more expensive than accepting a polynomially rare collision-free column bank. This distinguishes fixed-rank viability from the conditioned rank mixture.

## 5. Exact controls and historical bridges

Exhausted all 33,867 simple labeled graphs at sizes 1 through 6. Computed each ordinary rank and every principal deletion of size ≤3; exact t=1,2 counts matched the Möbius formula on all ranks. t=3 rank-two six-site count 15 matches the tripartite boundary. No stochastic evidence is needed for the asymptotic proof.

Three archive sources:
- [October tournament/graph trijections](https://github.com/eliottcassidy2000/math/blob/ac67aecd4a692923d0c37281e1e457fff95f47e7/05-knowledge/results/tournament_graph_trijections_20261020/TRIJECTIONS_AND_TREE_GAUGES.md) gives the exact fixed-observer disagreement chart. A uniform labeled tournament maps to a uniform graph but this rank property is observer-dependent (not an invariant of unmarked tournament).
- [March S329 staircase tomography reopened in December](https://github.com/eliottcassidy2000/math/blob/ac67aecd4a692923d0c37281e1e457fff95f47e7/05-knowledge/results/littlewood_archive_staircase_tomography_and_entropy_20261211.md) prices actual missing-data cycles rather than a dimension alone. Here deleting a vertex corresponds to projection of the actual radical, and forbidding all short linear dependencies is the precise erasure repair.
- [October Sha paired 5/11 recovery](https://github.com/eliottcassidy2000/math/blob/ac67aecd4a692923d0c37281e1e457fff95f47e7/05-knowledge/results/sha_marked_join_f1_20261029/RECOVERY_AND_ARITHMETIC.md) contrasts ambient paired forms with a shared scalar count. Here all forms with a given radical contribute the same symplectic quotient count, but code supports determine viability; no BSD claim.

Abstract input [marked row-deck completion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-row-deck-completion/archive-notes.md) retains the actual lost-coordinate complement. Peer link: Hardy's 2g+1 Eulerian odd-tree branch is the k=1 specialization; Heraclitus's full-kernel support is exactly t=1. Further question: which actual tournament conflict-graph families have such erasure-stable radicals? Uniform graph statistics cannot substitute for that realizability. 
