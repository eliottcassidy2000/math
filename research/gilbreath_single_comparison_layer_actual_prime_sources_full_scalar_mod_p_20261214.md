# One free comparison layer over actual prime gaps can fill a large odd scalar clock

The [multi-gate lattice saturation](https://github.com/eliottcassidy2000/math/blob/41e3b09cd2e18a6e099e16e5329e9fcd5d33ff88/research/gilbreath_dyadic_coexisting_gate_interactions_erase_integral_defect_20261214.md) is an integer span of signed boards, not a statement about a single board. For one scalar read, a limited but exact single-board result is possible: **put in the actual prime gaps**, allow the comparisons of just one named layer to vary independently as linear operators, and keep all other comparisons flat. This produces every residue on certain large odd clocks.

Let g_0=1,g_1,g_2,... be the successive full prime gaps beginning at 2. For N comparisons, use the actual prime gaps as input, put freely chosen signs ε_j in the very first linear comparison layer next to those sources, and keep the last N−1 comparison layers equal to the ordinary signed difference. Thus the left scalar is exactly
```
Σ_{j=0}^{N−1} (−1)^(N−1−j) binom(N−1,j) ε_j (g_(j+1)−g_j).
```
A choice of ε is a *single frozen signed board* for this expression. We do not require these chosen signs to be the actual inequalities.

For any fixed δ>0 small enough that the interval is nonempty, and all sufficiently large N, **every prime**
```
(1/2+δ)N ≤ p ≤ (2/3−δ)N
```
has every scalar residue attainable by such a board. More generally for any fixed integer k≥1, use compact subintervals of the range
```
1/(k+1) < p/N < (k+1)/(k(k+1)+1).
```
The statement is uniform over primes in a fixed compact subinterval. The value of ε can differ between target residues and primes; this is not claimed as joint controllability on the product modulus.

## Count actually usable sites, then augment inside a single modulus

By [Baker–Harman–Pintz](https://doi.org/10.1112/plms/83.3.532) and the prime number theorem, max_{j≤N} g_j=O((N log N)^0.525), so every nonzero g_(j+1)−g_j is a unit at p of order N. Only o(N) of those differences vanish: the [actual-prime fixed-depth literal-zero sieve](https://github.com/eliottcassidy2000/math/blob/main/research/weil_gilbreath_fixed_depth_uniform_large_modulus_divisibility_sieve_20261214.md) at d=1 gives o of the number of columns on dyadic prime intervals. Sum the finitely or geometrically many dyadic bounds above √p_N, and discard the initial O(√p_N) ranks; any few cone boundaries are harmless. Thus all but o(N) of the Lucas-supported sites really have a nonzero increment on the odd clock.

For p>N/2, write N−1=p+u, 0≤u<p. By Lucas, exactly 2(u+1)=2(N−p) values of j have binom(N−1,j) nonzero mod p, namely the two blocks 0≤j≤u and p≤j≤p+u. Therefore at least 2(N−p)−o(N) of the physical sign sites produce unit increments when flipped, and the assumed margin gives at least p−1. More generally if N−1=kp+u with k fixed, Lucas gives (k+1)(u+1) supported sites. The displayed range is the strict inequality (k+1)(N−kp)>p with a linear margin.

Fix any baseline signs. A flip at such a site adds a specified nonzero class in F_p (twice its weighted contribution with a sign). Starting with one attainable residue and admitting the sign sites one at a time, the attainable set changes A to A∪(A+c) for nonzero c. Unless A is already all F_p, this union grows by at least one: if it does not, A is invariant under translation by c, whose single cycle contains the whole field. By p−1 such independent sign choices one attains every residue, and each attainment is by one board, not a linear combination of boards.

This specifically closes the lattice-versus-single-board gap for **a scalar, a fixed prime clock and freely chosen signs in one layer**. It does not make the actual prime comparison signs free, change any input prime, or prove the actual wall remainder. Conversely, a theorem using only the presence of these unit gates cannot distinguish residues at such p; it must constrain which subset of gates the actual inequalities pick. This separates physical prime-source support from the unresolved sign law.

Three earlier routes: [the maximal-layer paired cube](https://github.com/eliottcassidy2000/abstract-structures/blob/80b38c24384efdf9f77c3a343823cded919cc28f/cards/marked-ray-escape/gilbreath-dyadic-maximal-layer-cube-repair.md) for separating a comparison's influence from an independent edge; [anchored Lucas recurrence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/odd-failure-collar-recurrence-lucas-rank.md) for reading the rank positions rather than only a global histogram; and [odd-modulus sign-independent colors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-odd-modulus-sign-independent-colors.md) for distinguishing a scalar that must match under all sign choices from one chosen via a marked chamber.
