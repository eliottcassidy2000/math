# 000117 — two safe Andrica seams need not share a middle prime

Cycle 184/223. Independent physical prime geometry. Following 116's robust pair matching, distinguish the mere success of adjacent seams from a common witness travelling through successive square rows.

For any prime p in square row n define phase α(p)=√p−n∈(0,1). A pair p in row n and q in row n+1 is Andrica-safe exactly when α(p)>α(q). No equality for distinct rows: √q−√p=1 would force p square. Sort all sites in a block of h consecutive rows by increasing phase, labelling the last row 1, the preceding row 2, …, the first row h. Then a safe chain through all h rows, read backwards, is a subsequence 1,2,…,h. The geometric problem is now precisely a labelled-word disjoint-subsequence problem.

## Exact general greedy/mincut theorem
Maintain F_j, number of completed j-prefixes (including those subsequently extended), initially zero. On letter 1 increment F_1. On letter j>1 increment F_j iff F_(j−1)>F_j. This consumes one unused prefix of length j−1. It maximizes F_h: inductively after each letter the greedy vector dominates every feasible assignment coordinatewise. If an alternative increments j to tie or surpass greedy from equal previous counts, it had F_(j−1)>F_j before the increment; greedy's preceding coordinate is at least as large, so greedy also increments. Each increment extends a distinct active chain.

Equivalently the maximum number of disjoint full chains is
ν_h = min_(0=t₀≤t₁≤...≤t_h=N) Σ_(j=1)^h #{letter j in (t_(j−1),t_j]}.
Reason: deleting those letters blocks every full subsequence by induction on j. Conversely any deletion set that destroys all subsequences admits such cuts: choose t_j immediately before the earliest remaining j that can extend the earliest preceding prefix, or N when it does not exist; then keep subsequent cuts at N. All j letters in its designated interval must have been deleted. Thus the mincut expression is exact, by unit-vertex-capacity Menger/max-flow on the ordered layered graph. It has a direct O(hN) running-minimum DP (and the greedy scanner is even simpler).

For h=3 with middle M and outer R,L in increasing phase order, this specializes to
ν₃=min_(u≤v)[R_prefix(u)+M_prefix(v)−M_prefix(u)+L_total−L_prefix(v)].
This is a shared-middle interval cut, not the minimum of separate seam matchings ν_LM and ν_MR. The latter is merely an upper bound.

## Actual prime fixture
The first obstruction to gluing already occurs at n=3:
row 3: 11,13;
row 4: 17,19,23;
row 5: 29,31.
The two pairwise matching counts are 2 and 1, yet ν₃=0. For row 3→4, the eligible middle primes are 17 and19; for row4→5 only 23 has a safe successor. Middle labels are disjoint. This is not a counterexample to Andrica, which needs separate adjacent seams, but it refutes automatically intersecting their witnesses.

Exact audit: sieve primes through 1001²; for n=2,…,998 form the three square rows. Compare phases without floating point: for rows n<m let d=m−n, u=q−p−d². Then α(p)<α(q) iff u>0 and u²>4d²p. Use this comparator in every merge. The greedy and three-row prefix-mincut agree in all 997 windows. In 808 windows ν₃<min of pairwise ranks; n=3 is the unique window with both pair seams positive but zero full chain. The histogram of pair-min minus triple rank is:
0:189, 1:255, 2:188, 3:110, 4:84, 5:64, 6:43, 7:30, 8:12, 9:14, 10:6, 12:2.
Thus the shared physical middle defect is widespread even though complete gluing failure is rare in this sample. Modular restrictions only delete letters; the cut theorem still holds.

## Fresh historical mechanisms
* [Shared-middle Gilbreath fast exact extremum](./gilbreath_shared_middle_fast_exact_extremum_20261215.md): keep one physical middle across contractions, not a Cartesian product of independent witnesses.
* [Third ternary Chan–Pak chain shadow](../05-knowledge/results/chanpak_third_ternary_chain_shadow_20261127/README.md): a third extension tests a genuinely new shared-chain requirement.
* [Ternary affine seam weighted matching](../05-knowledge/results/harmonic_chan_pak_ternary_affine_seam_weighted_matching_20261210.md): extend a named boundary by one child without discarding the old matching capacity.
* Hardy's exact square/pronic parity rows and Weil's quorum intersection result motivate this physical versus pairwise distinction. The exact n=3 prime example is the key new guard.
