# The 43 exact Collatz arrows between digit-cube basins, and a mixed reset

This extends the [nine-basin digit-cube theorem](../decimal_cube_divisor_alphabet_collatz_independence_20261204/README.md), the [13/43 digit bracket](../parity_dual_cube_digits_singer_13_26_20261204/README.md), and the [13–15 square-sum handoff](../square_sum_curvature_torsion_triangle_partitions_20261204/README.md). Define C as the sum of ordinary decimal cubes, T(n)=n/2 for n even and T(n)=(3n+1)/2 for n odd. B(n) names the eventual C-cycle of a positive input, using representatives 1,153,370,371,407,136,919,55,160. The cycle classification and convergence of C were proved in the linked finite-replay note.

## 1. Exact basin transition graph: 25 even, 18 odd

Since d³−d is divisible by 3 for every digit d and decimal place weights are 1 mod 3, C preserves the input residue modulo 3. Those three slices have 1,6,2 basins respectively. For a T edge:
- even n: target residue is twice source residue mod 3;
- odd n: target residue is always 2.

These conditions are sufficient: every ordered basin pair allowed by them occurs, in fact at infinitely many integers of the required parity. Therefore there are exactly 1+6·2+2·6=25 parity-even basin arrows and 9·2=18 parity-odd arrows. There are 43 arrows counting colors, or 31 distinct ordered pairs if one forgets the parity color. Equality with the earlier 43 readout is numerical; the graph here is a transition graph, not a tournament.

### Proof by independent decimal blocks

Group digits into blocks of width three (base 1000). In all constructions high blocks of m are chosen from {0,1,4,5,6,7,37}, and the bottom block is zero; 2m and 3m are then carry-free between blocks.

For an even edge n=2m→m, choose a block only among d=1,5,6,7. Its contribution to (C(m),C(2m)) is respectively

    (1,8), (125,1), (216,9), (343,65).

For a prescribed pair (X,Y) use the nonnegative deficit coordinate δ=8X−Y. The contributions to δ are 0,999,1719,2679; gcd(999,1719,2679)=3. When δ is divisible by 3, choose bounded nonnegative counts of blocks 6 and 7 so their deficit sum agrees with δ modulo 999. This is possible because they generate all multiples of 3 in Z/999 and their coefficients can be reduced to 0..998. The remaining deficit is filled by blocks 5, and the remaining first coordinate by blocks 1. Both remaining coefficients are nonnegative for sufficiently large X,Y with 0.1≤Y/X≤1, since this entire interval lies strictly between the two extreme slopes 1/125 and 8. This proves exact control in that cone modulo the necessary residue.

For an odd edge n=2m+1→3m+2, subtract the bottom-block contributions (1,8) from (C(n),C(T(n))). Blocks d=5,4,1,37 contribute, in that order,

    (1,126), (512,9), (8,27), (407,3).

Now use δ=126X−Y for the shifted coordinates and bounds from slopes 9/512 and 126. Block deficits are 0,64503,981,51279, with gcd(64503,981,51279)=3. Choose bounded nonnegative numbers of blocks 1 and 37 to correct the deficit modulo 64503, fill the remainder with blocks 4, and fill the first coordinate with blocks 5. Again both coefficients are nonnegative far enough inside the cone. The exact residue requirement for the original second coordinate is C(T(n))=8 mod 3. In particular the block 37, with 3·37=111, is essential to this proof as a carry-free source of deficit not divisible by 9.

For either edge type, to prescribe basin labels, choose the two desired output values of C as cycle representatives multiplied by powers of 10. This keeps each in the desired basin, preserves mod 3, and allows their ratio to be placed in [0.1,1] by shifting the two exponents relatively. A common further shift makes the counts arbitrarily large and stays in the needed interior after the bottom-block subtraction. All prescribed transitions thus have infinitely many witnesses; alternatively move a used high block to arbitrary new positions. Necessity has already been proved by mod 3.

Finite replay: just scanning n=1,...,5528 already exhibits all 43 colored edges. For example 6→153-basin via the actual edge 6→3 is a basin loop that is not an integer loop. Likewise from the 153-basin the odd starting values 3 and 51 exhibit the arrows to the 371 and 407 basins respectively. The actual edges are 3→5 and 51→77.

## 2. A literal common return word, but not a Collatz proof

After iterating C until the input reaches its periodic set S of 15 positive integers, apply the following single word left-to-right (powers are repeated operations):

    T C^9 T C^4 T^2 C T^5 C.

This 24-operation word maps all of S to 1. The distinct state sets at block boundaries are:

    after T:       2,68,80,83,122,125,176,185,200,230,326,557,611,1379,2189
    after C^9:     371,713,737
    after T:       557,1070,1106
    after C^4:     92,134
    after T^2:     23,101
    after C:       2,35
    after T^5:     1,10
    after C:       1

Thus every positive integer reaches the same prescribed state under the adaptive mixed rule. There cannot be a *fixed* finite word that resets the whole positive line: both maps are surjective there, with preimages 2x under T and the decimal repunit of length x under C. A composition is surjective as well. The adaptive prefix C-until-periodic is essential.

This does not give T-only convergence. The route inserts digit-cube edges that need not be along a T orbit. For example a T-only backward tree rooted at a positive multiple of 3 contains just its doubles 2^k times the root, since no odd shortcut step lands at residue 0. In the basin graph the 153-basin has outgoing odd arrows to both residue-2 basins, and the two nonzero residue shelves communicate, but neither ever leads back to residue 0 under T. The graph also has fake circuit witnesses such as its even basin loop. No descent function on the nine basin labels alone can strictly decrease on every T edge that has not already reached 1. To turn this mixed result into a T-only argument one needs a lift or a descent that retains more integer information than the cube basin.

## 3. A reciprocity tournament and its exact separation from square-sum joins

On any set of distinct primes p=3 mod 4 orient p→q when the Legendre symbol (p/q) equals 1. The opposite direction then has the opposite sign by quadratic reciprocity, so this is a tournament. The nine Ogg primes of this type are 3,7,11,19,23,31,47,59,71. In particular 3→11→7→3 is a directed triangle. These are genuine closing arcs, but none of the undirected square-sum contacts can occur between odd labels of this same mod-4 class: their sum is 2 mod 4. More generally square-sum contacts on odd labels join opposite classes 1 and 3 mod 4, while this reciprocal orientation uses only the class 3 internally. On the prior square-sum board, 13 and 14 merge components, while 15 closes the five-cycle through 1,3,6,10,15; that cycle has even labels and does not conflict with the odd-only bipartition.

Complementary laws also read the actual next shortcut parity. For epsilon=±1 and T_epsilon(n)=(3n+epsilon)/2 on odds and n/2 on evens, put N=2n−epsilon. For positive N the Jacobi supplementary laws give
`(−1)^n=−epsilon·(−1/N),quad (−1)^{T_epsilon(n)}=(2/N)`.
Checking n mod 4 proves both identities. This validates a shared mod-8 phase for Collatz and reciprocity, not a claim that a finite phase predicts the rest of the orbit. In particular 13 and 15 are not a reciprocity arrow of the displayed kind: using Jacobi symbols, (13/15)=(15/13)=−1.

Finally the cyclic torsion orders 13,14,15 are absent for elliptic curves over Q and do occur over quadratic fields by the [quadratic torsion classification](https://www.cambridge.org/core/journals/nagoya-mathematical-journal/article/torsion-points-on-elliptic-curves-defined-over-quadratic-fields/C8C9FE09C6FF63216D60ABF5EB874E44). This is a change of base field, not a move in the basin graph. It is useful as a reminder that an obstruction depends on the permitted moves; it does not make the three consecutive labels a dynamical cycle.
