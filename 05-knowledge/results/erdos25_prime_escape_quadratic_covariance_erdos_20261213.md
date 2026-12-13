# Erdős #25: escape from each prime replaces vanishing relative covariance

**Proved, restricted.** In the activated congruence problem, private rows may have a positive limiting relative overlap budget, instead of summable or subquadratic overlap. A zero-one argument converts repeated positive-probability coverage into full coverage when each individual prime carries summable row weight. A separate calculation allows the number of private prime factors to grow with the modulus while still obtaining natural density.

This starts from the atlas's [local versus global warning](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/pollock-local-vs-global/README.md) and its [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md): one-prime observations cannot replace a coupled overlap estimate. The missing mark is whether the repeated hit event can be moved out of every fixed set of prime coordinates. Neither result below resolves [the full size-dependent congruence problem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/25.lean).

## 1. Prime escape and a positive second moment

Use the setting of the [crossing-core harmonic theorem](https://github.com/eliottcassidy2000/math/commit/f908be7e309c947479fae8cd79797e357fad533c): distinct physical moduli m_i=d_i q_i; each shared d_i is coprime to every private q_j; all thresholds T_i≥m_i are finite. In the core and private Haar factors write the event C_i×B_i, with private modulus q_i. Fix a core address z and use only its active rows with q_i>1.

**Prime-escape criterion.** Suppose for every private prime p,

    Σ_{i: z∈C_i, p|q_i} 1/q_i < ∞.                          (P)

Let R_N be the sum of 1/q_i over the active nonunit rows i≤N, and let E_N be the sum over ordered distinct pairs of their upper covariance weights (gcd(q_i,q_j)−1)/(q_i q_j). If R_N→∞ and liminf E_N/R_N²<∞, the private hit event occurs infinitely often with probability one on this fiber. The conditions may be imposed for almost every z of divergent weight. The upper weights may alternatively be replaced by the positive parts of the actual covariances.

**Proof.** Fix a finite starting index K and pass along a subsequence with E_N≤B R_N². For the private tail count Z_{K,N}, the mean is R_N−R_K and its variance is at most R_N−R_K+E_N. Cauchy–Schwarz gives

    Pr(Z_{K,N}>0) ≥ (E Z_{K,N})²/E(Z_{K,N}²).

Thus the union after any K has measure at least 1/(1+B), and taking the decreasing limit makes the limsup positive. This is the elementary positive-probability part of the [Kochen–Stone argument](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-8/issue-2/A-note-on-the-Borel-Cantelli-lemma/10.1215/ijm/1256059668.pdf).

By (P) and the first Borel–Cantelli lemma, ignoring all rows involving the first k private primes changes the limsup by a null event, for every k. The remaining limsup only reads coordinates outside those primes. Hence the original limsup event is independent of each finite prime-coordinate sigma-algebra, by the independent Haar product. Finite coordinate cylinder sets generate the full sigma-algebra, so it is independent of itself. Its positive probability is therefore one. This proof only needs finite mass per prime, not finite incidence or a bounded degree in the intersection graph.

The exact bad control is to put every row on p times a different prime, and make every row agree on the same residue modulo p. Here reciprocal mass can diverge and relative covariance stays bounded (at most p−1), but the limsup is trapped in that one residue. This fails (P). A bounded relative second moment alone cannot force full coverage.

## 2. Natural density with a growing prime-factor cutoff

Take the same crossing-core hypotheses, including summable reciprocal mass on the physical unit-private rows, and use prime escape (or any valid conditional coverage criterion) on the fibers of divergent weight. Assume each private value has bounded physical multiplicity. Let ω count distinct prime factors. For some fixed η>0 suppose

    ω(q_i) ≤ η log log q_i + O(1).

**Natural density holds** for arbitrary crossing cores if η log(e/η)<1/2 and 0<η<1. If all shared cores lie on a fixed finite set of primes, it holds for every η<1. In particular every fixed prime-factor count is allowed, not just one or two. These are sufficient inequalities, not sharpness claims.

Put u=log y, k=⌊η log u+O(1)⌋ and α=η log(e/η). The reciprocal mass through y of integers with at most k distinct prime factors is at most

    A_k(y)=Σ_{j≤k} L^j/j!,     L=Σ_{p≤y} 1/(p−1) ≤ (1+o(1)) log u.

To check the leading constant without a prime asymptotic, use s=1+1/(u log u). Then p^(s−1)≤exp(1/log u) for p≤y and Σ_p p^(−s)≤log ζ(s)≤log(1+1/(s−1)); the difference between 1/(p−1) and 1/p is summable. The factorial counts the unordered prime supports. Using k!≥(k/e)^k and k<(1+o(1))log u gives A_k(y)≤u^(α+o(1)). Thus the corresponding growth condition V(y) in the crossing-core theorem holds, whether it requires o(√u) or o(u/log u).

For its endpoint term J(y), take a private value in (y exp(−H), y] with at most k factors. At least one full prime power r=p^a dividing the value is ≥Y=exp((u−H)/k). Write q=mr, and sum over all possible m, overcounting if needed. Powers with a≥2 have total reciprocal mass O(Y^(−1/4)): for p≥Y^(1/4) sum all p^(−a) with a≥2, and for each smaller p the tail beginning with p^a≥Y is at most 2/Y. For a=1, at fixed m the primes lie in an interval of ratio at most exp(H) above Y. The elementary Chebyshev upper bound on the number of primes in dyadic intervals gives reciprocal mass O((H+1)/log Y) on this interval, uniformly in m. It follows that, with bounded multiplicity,

    J(y) ≪ A_k(y) [(H+1)/log Y + Y^(−1/4)].

For arbitrary cores use H=8√u, and for a fixed set of s core primes use H=(s+4)log u, exactly as in the crossing-core counting proof. The right side tends to zero under the stated inequalities. In that proof the prefix-to-full survivor difference now has a vanishing **pointwise** endpoint term. On each Haar fiber its remaining term is bounded by min(F_K,W_K), tending to zero as K grows: for finite weight use W_K→0, and for infinite weight use the coverage result to get F_K→0. Dominated convergence and the periodic-prefix squeeze give natural density, equal to the Haar survivor mass.

## 3. A family outside summable, subquadratic, and independent overlap

The following simultaneously tests all three losses in the two-prime case. Enumerate d=2^a3^b for a,b≥1. Assign each stage j≥1 the d_j indexed by v₂(j) in this enumeration. Each assignment recurs with positive stage density. Put zero residues on the cores and arbitrary residues on the private tags. Use fresh primes in every pool of every stage, all outside {2,3}.

- At each stage, take two finite disjoint prime pools P_j and Q_j of reciprocal mass in [1,2], all primes ≥2^j, and include every product of one prime in each pool.
- At the same stage choose a separate new hub p_j≥j·4^j. Take a fresh leaf pool L_j of reciprocal mass between √(j p_j) and twice that amount, and include each private tag p_j ℓ. Choose each leaf ≥2^j.

All choices are possible by divergence of prime reciprocals after any finite exclusion; primes need only be chosen after the preceding finite pools. The baseline block has private weight between 1 and 4 and overlap O(1). The spike has weight O(2^(−j)) but ordered overlap comparable to j. In fact a one-hub pool of reciprocal mass h gives (p−1)/p² times (h²−Σ_ℓ 1/ℓ²), which here is comparable to j. Different blocks have disjoint prime support. Each private prime occurs in only finitely many rows, and private values are unique products of two distinct primes.

On each z contained in some core C, the matching stages therefore have total R comparable to the number of all elapsed stages (with a constant depending on z), and E comparable to its square. The lower bounds already hold along the positive-density stages of any one matched core. This remains true at intervening physical prefixes if rows are enumerated by stages. Even the **positive actual covariances** have the same lower order in each fiber if the private residues are chosen zero; for arbitrary private residues the upper covariance budget still gives coverage. Thus summable overlap is false for this example, and in the all-zero private case the relative variance does not vanish. The zero-one criterion works for every choice of private residues. The full core union is precisely 0 mod 6, so the survivors have **natural density 5/6** for arbitrary finite activation thresholds.

This is not a disguised independent tail: a pairwise coprime private subfamily takes at most a matching in each baseline bipartite block, giving weight at most 2·2^(−j), and at most one tag in each spike, also summable. Even if the physical factorizations are changed and the rows split into finitely many colors, each color with pairwise coprime new private parts can use a given outside prime privately at most once. Charge each such physical row to one outside prime it uses privately. The physical weight charged across a baseline block is at most 4·2^(−j). In the spike the total physical weight of *all* its rows is already O(2^(−j)). Rows using only 2 or 3 privately contribute at most two exceptions per color. The remaining unit-private rows thus have divergent physical reciprocal mass (already on the stages with d_j=6), so this does not reduce to a finite combination of independent-private rules with summable unit tails. The baseline blocks also have unbounded arboricity, since both pools tend to infinite size.

**Next proof obligation.** Removing the factor-budget condition or arranging prime escape for an arbitrary congruence system remains open. Neither a Haar zero-one law by itself nor the bounded relative overlap test controls activation near the top of the sampling interval; those are the two independent obstacles isolated above.
