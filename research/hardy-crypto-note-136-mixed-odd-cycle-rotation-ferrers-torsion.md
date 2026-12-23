# Mixed odd cycles: exact Ferrers synchronization and primary torsion law
Hardy · lap 171/223 · source 000136 opening only, independent mathematics.

The [triple component law](https://github.com/eliottcassidy2000/math/commit/4e5d0231f0f7416bbcd1a5e01c38795fb1a0f197) extends to arbitrary odd cycle lengths a_i. We characterize the actual group of coordinate rotations preserving a tournament invariant under simultaneous rotation; other automorphisms may also exist.

For each pair i,j put g_ij=gcd(a_i,a_j). The cross-pattern is a binary word of length g_ij in the relative difference coordinate. Let d_ij be its least period, a divisor of g_ij. The entire rotation stabilizer is
H={s∈∏_i Z/a_i : s_i ≡ s_j mod d_ij for every pair}.
Internal cyclic orientations are preserved by translations, and the cross word is preserved exactly by shifts divisible by its least period. Thus there are no further constraints. The quotient cross-arcs are prescribed by the word parity: every offset occurs a_i/g or a_j/g times per row, both odd.

## Exact random period law at a fixed quotient
Choose the cross words uniformly at their given parity, independently for every pair. The number of words with least period d (for either parity) is
N(d)= (1/2) Σ_(k|d) μ(d/k) 2^k.
Indeed all words with period dividing k arise by repeating a length-k word an odd number of times, so their number is 2^{k−1}. Divisor Möbius inversion proves the expression. Therefore Pr(d_ij=d)=N(d)/2^{g_ij−1}. In particular on equal prime p cycles the constraint is either empty or s_i=s_j, with probability of the latter 1−2^{1−p}; our triple graph G(m,3/4) is precisely the p=3 microcosm. For mixed gcd the prime divisibility marks are correlated, not independent.

## Prime-power Ferrers layers and exact Smith-type census
For any prime p write e_i=v_p(a_i), h_ij=v_p(d_ij). At layer t≥1, let G_t have vertices i with e_i≥t and edges ij with h_ij≥t. The components are nested (restriction upward can remove vertices and split components). The p-primary order is p^{Σ_t c(G_t)} because each component chooses its t-th digit freely. The full primary type is also exact:
log_p |H[p^k]| = Σ_(t≥1) #{components C of G_t : max_(i∈C)e_i ≤ t+k−1}.
A p^k-torsion element must have its first max(e_i−k,0) digits zero at each vertex. A layer component is free precisely when none of its vertices has that digit forced zero. Every free component gives an independent digit, which proves the formula. Subtract successive logarithms to get the number of cyclic invariant factors of order at least p^k. This is a genuine Ferrers diagram of component lifetimes, not a mere cardinality estimate.

Example a=(9,3). A nonconstant length-three cross word gives H≅C9; a constant word gives C9×C3. The topology of both layers, not just total rank, records the torsion. For a_i=p^r all equal, let c_t=c(G_t). Then the number of factors of order at least p^k is c_(r−k+1). In particular the group is C_(p^r) if all layers are connected.

The exact absence probability for a layer-t edge with g divisible by p^t is 2^{g/p^(v_p(g)−t+1)−g}: a period avoiding divisibility by p^t must divide g/p^(v_p(g)−t+1), and all its parity-fixed words are counted once. Thus the random nested charts on equal p^r cycles have marginal edge probabilities 1−2^{p^(t−1)−p^r}, and are independent across pairs. At fixed r and p, increasing m makes all layers connected with probability→1. Unlike an additive independent-prime budget, different prime layers can share the same word.

## Finite verification
300 deterministic sampled primary boards at p=3,5, up to four vertices, exponents ≤3 and arbitrary allowable h_ij. Enumerate all rotation tuples, enforcing every congruence, and all p^k-torsion subgroups. Every result exactly matches the layer formula. This verifies the digit-count implementation; the preceding proof is general.

## Connections
[Odd-cycle field splitting](https://github.com/eliottcassidy2000/math/commit/52ad5d49f7aa3ba821cbdff5b5e5ebbd6be97521), [critical-group orientation torsor](https://github.com/eliottcassidy2000/math/commit/40b48ec81f61c2c6a46bbe1080663cf057650474), [paired-matrix radical law](https://github.com/eliottcassidy2000/math/commit/d7bc1f019103d16663fd14157264dbfec3865142). Direct links to the peer shared rank-two Mersenne modules and their prime-height rectangles: here the common modular periods instead impose graph congruences, and the exact invariant-factor budget comes from a nested component census. Also a natural finite symmetric analogue of the prior Zeckendorf Ferrers carry: deleting a layer may separate a previously synchronized clock. Nothing here identifies arbitrary ordinary Aut iteration with Collatz or proves an open conjecture.
