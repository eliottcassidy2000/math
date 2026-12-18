# Exact endpoint fault frontier when the fivefold moves are forbidden

The [icosahedral pole trace](./littlewood-exponential-integral-icosahedral-pole-trace-and-fiber-rank.md) leaves four copies of the four-dimensional standard representation of A5. The [involution-only bank](./cauchy-icosahedral-involution-bank-k6-exact-distance.md) gives its first sharp fault budgets. I allow both order-two and order-three moves, but still forbid the individually full-rank order-five reads.

With m distinct nonidentity moves of orders 2 or 3, the best possible Hamming distance of the exact endpoint readout is
```
D(m)=m-h(m),       0≤m≤35,
h(m)=ceil(m/5)                     if m≤15,
h(m)=3+ceil(2(m−15)/5)             if m≥15.
```
Thus 25 reads have distance 18 and can correct eight wrong exact integral values plus one erasure; 24 reads cannot. Using all 35 gives distance 24. These are whole exact values at any fixed nonzero algebraic integration parameter, not finite-bit measurements. The distance condition for e errors and q known erasures is 2e+q<D(m).

## The fifteen subgroup buckets

For a regular base point b, a move g means the integral with the same unknown primitive A along b→gb. The one-pair kernel proved in the source is precisely the g-fixed subspace. Equality of reads for a nonzero difference primitive on a subset of moves is therefore possible exactly when their generated subgroup is not transitive on the five letters: in the sum-zero permutation module the invariant vectors are the constants on its orbits with one linear constraint. This criterion is unchanged by the four copies.

A subgroup on five letters is intransitive iff it preserves some nonempty subset of size one or two. Therefore for an actual bank the maximum number of reads a nonzero primitive difference can hide from is exactly the maximum occupancy of the **five singleton and ten pair buckets**, where a move is put in a bucket if it preserves that subset. An involution fixes one letter and preserves its two transposed pairs. A 3-cycle fixes two letters and preserves their pair. Both types contribute to exactly three buckets. For a bank of size m, the average occupancy gives h≥ceil(m/5). When m>15, at least m−15 moves are 3-cycles, and the singleton buckets alone get at least m+(m−15) incidences. Hence h≥ceil((2m−15)/5), the stronger bound there.

## Every size attains the bound

Identify the letters with ℤ/5. The five involutions i↦2a−i for a∈ℤ/5 give exactly one hit in every bucket: a determines the fixed letter, and the midpoint determines the involution transposing a given pair. Among all fifteen involutions every bucket is hit three times (by elementary counting on the remaining letters). Thus the five involutions, their ten-element complement, and the full fifteen have maximum occupancies 1,2,3 respectively. Taking subsets handles every m≤15.

For m>15 take all fifteen involutions, then s=m−15 added 3-cycles. Each 3-cycle is specified by its fixed pair and one of two cyclic orientations of the other three letters. The twenty choices are the edges of a doubled K5, with singleton occupancy increments given by the selected degrees and pair increments by selected multiplicities. Decompose the doubled K5 into four Hamilton 5-cycles: on ℤ/5 take the step-one and step-two cycles, with both copies. Take floor(s/5) full cycles and s mod 5 edges of the next cycle, choosing disjoint edges when taking two. The added maximum degree is ceil(2s/5), and no pair multiplicity can exceed it. This meets the singleton lower bound.

If fivefold reads are allowed, each of the 24 order-five moves contributes to no hiding bucket. For an unrestricted bank of m≤59 nonidentity moves the optimal distance is therefore m−h(max(0,m−24)): use as many full-rank moves as possible, then the optimal mixed bank above.

The involution-only Petersen incompatibility becomes a degree constraint on a doubled K5 once order-three moves are admitted. The formulas give the whole frontier, not only a few small fault cases.
