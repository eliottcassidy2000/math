# Short-burst winding budgets and exact optimal-bank counts

Use the paired winding read of [Gauss's lane-and-longer table](gauss_gilbreath_winding_burst_all_distances_20261212.md) and [Ramanujan's short-distance-three theorem](ramanujan_gilbreath_cap18_exact_short_burst_winding_budgets_20261212.md). There are four cyclic sides, with m columns per side and two antipodal read pairs per column. For a known burst of length b=1,2,3, the exact budgets for inter-sector distance d are:

| b | d=1 | d=2 | d=3 | d=4 |
|---|---|---|---|---|
| 1 | 4m | 6m | 8m | 10m |
| 2 | 4m | 6m | 8m | 12m |
| 3 | 4m | 8m | 10m+2[m even] | 14m |

Discard incomplete pairs and inactive sides. A full side has baseline two and drops one if hit; a partial side has baseline one and drops one if a vulnerable mark is hit. Marks are on the collapsed circle of length 8m and complementary positions 4m apart. Every nonempty burst can cause a drop, hence baseline at least d+1 and cost at least 2m(d+1).

For b=1 the baseline floor is enough. For b=2 opposite full or weak sides never drop together. Distance four is exceptional: baseline five needs either two full sides and another partial, or one full and three partial. Any full-side adjacency causes a simultaneous drop, and two opposite full sides conflict with any weak mark on another side. Thus baseline six is necessary and sufficient. For b=3 and d=4, baseline six still fails: the three full-side case drops three on the interval covering them; any weak mark in the two-full/two-partial case can be hit together with both full sides. Baseline seven is sufficient, since at most three sides drop.

For b=3,d=2, baseline three would need weak marks separated by at least three. A full and partial conflict, leaving only three partial sides. After rotating, their permitted residues in each four-site block are 0,1,2, so at most one mark fits per block, at most 2m total. The probe cost of these three partials is 12m minus twice the number of marks, at least 8m. Two full sides attain 8m.

## Counts of all labelled optimal banks

Let q=2^m. For b=1 the count for each d is the coefficient of z^(d+1) in (1+qz+z²)^4. The remaining counts are:

| b | d=1 | d=2 | d=3 | d=4 |
|---|---|---|---|---|
| 2 | 4+4q+2q² | 8q | 2 | 4+6q² |
| 3 | 4+4q | formula below | 8 if m odd; 24m if m even and m>=4; 64 at m=2 | 4q |

For b=2,d=1 an adjacent pair of weak sides must choose complementary marks each block; opposite weak sides choose freely. For b=2,d=2 the full–weak pairs must be opposite, while three weak sides alternate within each consecutive triple and can choose either parity per block. For b=2,d=3 a baseline-four bank must place two full sides opposite: one full with two weak contains a conflict at an adjacent weak side, while four weak marks must alternate everywhere around the collapsed circle. That alternation is invariant under the even half-turn, in conflict with complementation. For b=2,d=4 any baseline-six floor bank works. For b=3,d=1, opposite weak sides must alternate on the even-site grid and this again violates complementation; adjacent weak pairs choose independently on one half. For b=3,d=3 use the alternating conflict cycle. The even-case repair has 4 choices of full side, 3m choices of a weak column upgraded to full, and 2 complementary path assignments. The additional m=2, baseline-four optima have five weak marks with cyclic gaps 3,3,3,3,4. They are precisely the 16 rotations: the repeated residue occurs four apart, not antipodally, so every pattern is allowed.

For b=3,d=2, there are six two-full banks, 12q one-full/two-weak banks, and two transfer contributions. Four weak sides must avoid both 000 and 111 around the collapsed circle; complement at the antipodal seam gives trace L_(4m)-chi_m, where L is Lucas and chi_m=2 if 3|m and -1 otherwise. The two complement blocks are the Fibonacci block and a block with primitive cube-root spectrum. For three partial sides, every block has precisely one mark. Write its residue r_j in {0,1,2}. The only forbidden transition is 2->0, and antipodal blocks use distinct residues. The transfer on ordered distinct pairs closes with a swap. Its symmetric block has characteristic x(x²-5x+2); the skew block has x²(x-1). Exclude the two unused-side cases (each q) and multiply by four choices of omitted side. The total simplifies to
`2 + 4q + L_(4m) - chi_m + 4(r_+^m+r_-^m)`,
with r_±=(5±sqrt(17))/2. At m=8 this is **5,621,702**.
