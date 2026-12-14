# Almost all power-close scalar wall clocks, by collision energy over the primes

The [erased-block scalar bound](https://github.com/eliottcassidy2000/abstract-structures/blob/c8ed399df0214ab4f9488fcd9af96543fa927fdd/cards/marked-ray-escape/gilbreath-near-depth-scalar-clock-erasure-optimization.md) reaches every prime until N−N exp(−c log N/log log N), c<log 2. We obtain a **power-distance** window for almost all clock primes, by changing what is averaged: over primes keep the same actual source tape and the same block, instead of union-bounding over all coefficients a source block might have had.

Let N be the depth, let X_j be the actual full prime gaps (including the initial gap 1), and let d_j=X_(j+1)−X_j. Fix any ε>0 and assume N^(1/2+ε)≤H≤N/(log N)^4. For primes p in [N−2H,N−H], use the one-layer model: the signs facing the source are free, and the remaining N−1 layers are flat signed differences. Then every residue is attained by a single frozen board for all but
```
O(N (log N)^2/H)
```
clock primes in this interval. No prime count in this short interval is assumed for the exception bound. In particular for every fixed α∈(17/30,1), set H=N^α. By [Guth–Maynard's short-interval prime number theorem](https://arxiv.org/abs/2405.20552), there are asymptotically H/log N clock primes there; all but a proportion O_α(N^(1−2α)(log N)^3)=o(1) have full scalar coverage.

## Fixed small-rank blocks, distinct integer subset sums

Take the first L=floor(H/2) source comparisons and erase each site with d_j=0 or |d_j|>B=ceil((log N)^2). The total actual gap mass over these ranks is O(H log H), so O(H/log N) over-cap differences are erased. The fixed-depth prime zero sieve, summed over actual prime-value bands in this prefix, shows that the literal zeros are o(H). This erasure is determined by the actual tape before any clock prime is chosen. Divide into groups of K=ceil(8 log₂ N) consecutive sites and keep the groups with at least K/2 active sites. There are J of order H/K such groups.

At a surviving j take the signed contribution (up to a common sign or a factor of 2) w_j=(−1)^j binom(N−1,j)d_j. The absolute weights within each group are superincreasing. Indeed adjacent raw binomial values increase by a ratio ≥N/(2H)≫B on the whole prefix. Since every active |d_j| lies in [1,B], consecutive *retained* weight magnitudes grow by a factor >2 for large N. Every nontrivial difference of two subset sums is therefore a nonzero integer, with its magnitude controlled by the largest surviving weight. Signs do not affect that argument.

## Collision counting before taking a scalar sumset

For a group beginning at j and a particular ordered pair of distinct subsets, divide its nonzero integer difference by binom(N−1,j) and multiply by the common denominator (j+1)...(j+K−1). This gives a nonzero integer of magnitude at most 2KB·N^(K−1). At all clock primes under consideration the denominator is a unit and so is the divided binomial: j≤L≤N−1−p, hence j lies in the first Lucas block. So any clock collision of these two subsets requires this bounded, nonzero integer to vanish mod p. Each such integer has O(K) prime divisors of size comparable to N (take logarithms). This is the essential structural gain: the actual vector need not be chosen anew as the prime varies.

Let E_b(p) be the collision probability for two uniformly random subsets of the active sites of group b, and let E_b^*(p) remove the diagonal contribution 2^(−number of active sites). Summing over the clock primes and all ordered off-diagonal subset pairs, then dividing by their ambient number, gives
```
Σ_p E_b^*(p)=O(K),  hence  Σ_p Σ_b E_b^*(p)=O(KJ).
```
If S_b(p) is the group sumset, Cauchy–Schwarz gives |S_b(p)|≥1/E_b(p). Thus
```
Σ_b |S_b(p)| ≥ J²/Σ_b E_b(p).
```
Except for O(NK/J) primes one has Σ_b E_b^*(p)≤J²/(4N), by Markov. The J diagonal terms total at most J N^(−4), also at most J²/(4N). Consequently the total of the set sizes is at least 2N at each remaining clock. Adding the actual disjoint groups with Cauchy–Davenport yields all of F_p, since p+J−1≤2N. Any residues contributed outside the chosen groups, including erased sites, are fixed and only translate the result. Since J≫H/K, the exception bound is O(NK²/H) as claimed.

This proves **one actual sign assignment per requested residue** in the stated frozen linear experiment. It says nothing about a uniform sign assignment that works at all clocks simultaneously, or about which assignment the true comparison rule makes. The exception count remains useful for any H in range even without a short-interval PNT. It is not inferred from a random gap model or from independence across the resulting moduli.

Three archive routes: [composite-denominator lonely-runner leaks](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/lonely-runner-composite-denominator-disproof-s380.md) for tracking which clock can identify a specific pair; [the forced unit-witness count](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/forced-witnesses-and-the-unit-residue-condition-klein-S424.md) for checking invertible factors before transporting a residue; and [the AMM dual/front separation](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/amm-dyadic-fibonacci-near-miss-and-dual-front-two-coordinate-reframe-kps-S188.md) for not confusing a density-of-feasible-witnesses statement with a selector. The scalar support is even more plentiful than a fixed-prime worst-case count suggests, while the prime-2 wall still needs a signed-transport law.
