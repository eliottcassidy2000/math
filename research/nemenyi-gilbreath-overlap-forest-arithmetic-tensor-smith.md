# The Gilbreath carry tensor has an exact overlap-forest Smith law

In the [prime difference array](https://doi.org/10.1090/S0025-5718-1993-1182247-7) the update is |y−x|. This extends the archive's [named-middle-port arithmetic tensor](https://github.com/eliottcassidy2000/math/blob/d51ed8bf08e911d91316cacc6ac11d7224351057/research/braid-transport-arithmetic-tensor-geometry-archive-concordance.md) and [half-residue carry in Rule 90](https://github.com/eliottcassidy2000/math/blob/d51ed8bf08e911d91316cacc6ac11d7224351057/research/gilbreath-rule90-half-residue-gate-carry.md). The new statement concerns the exact local joint table on two specified height alphabets, not just the observed portion of one prime triangle.

## 1. Name the threshold shared by the two legs

After subtracting the signed difference, the exact arithmetic correction is the carry
```
C(x,y) = (|y−x|−(y−x))/2 = max(0,x−y).
```
It is already an integral contraction:
```
C(x,y) = Σ_k 1[k≤x] · 1[y<k].
```
Both legs must use the **same** integer threshold k. Thresholds can be grouped into overlap intervals without replacing the integral weights by mere overlap occurrence. For a row tape X and signed difference ΔX_i=X_(i+1)−X_i, let C^(t)_i=C(X^(t)_i,X^(t)_(i+1)). The exact accumulated carry is
```
X^(r)=Δ^r X^(0)+2 Σ_(0≤t<r) Δ^(r−1−t) C^(t).
```
Modulo 2 this is Pascal/Rule 90. For a proof of a wall bound the sum still needs the actual size and joint arrangement of the carry entries. The factorization only describes a local source matrix.

## 2. Exact rectangular cut, including mixed residue alphabets

Take strictly increasing row heights x_1<⋯<x_m and column heights y_1<⋯<y_n. Add x_0≤min(x_1,y_1) and y_(n+1)≥max(x_m,y_n). Subtract the preceding row and take successive backward differences of the columns (column j minus column j+1). These are invertible integral basis changes, including for rectangular matrices. They turn C into the weighted matrix
```
W_ij = length( (x_(i−1), x_i] ∩ (y_j, y_(j+1)] ).
```
This weights each named shared-threshold interval by its actual number of integer points. The support bipartite graph is a forest: for i<i', positive overlaps in those two rows cannot have their column order reversed. In a cycle the earliest row has two neighboring columns j<j'; the lower neighbor at j must meet a later row, giving exactly such a reversal.

Every square minor of W is therefore either zero or, up to sign, the product of the weights in its unique perfect matching. Two perfect matchings on the same vertex sets would give an alternating cycle. Thus:
* The rank over F_p, equivalently the smallest number of separable one-coordinate terms for this table over F_p, is the matching number after deleting all edges whose lengths are divisible by p.
* If μ_p(k) is the minimum sum of p-adic valuations of the edge weights in a k-edge matching, the kth nonzero local Smith exponent is μ_p(k)−μ_p(k−1), with μ_p(0)=0. The reason is that the kth determinantal divisor is the gcd of the nonzero kth minors.
* On a common alphabet x_1<⋯<x_m the nonzero diagonal factors before sorting for Smith normal form are the m−1 adjacent gaps. In particular on 0,1,…,H every one of the H directions survives over every field. Thus no uniform constant-size separable bilinear compression can carry the exact signed-to-absolute correction for arbitrary capped input domains. This is specific to separated tensor factors, not a lower bound for arbitrary digital comparison algorithms.

Example: X=(2,8,14), Y=(0,5,11) gives interval weights with successive rows (2,0,0), (3,3,0), (0,3,3). The integral Smith form is (1,3,6). The same table has rank 3 modulo 5, rank 2 modulo 2, and rank 1 modulo 3. An odd wheel residue cut and a dyadic carry cut really can lose different transport directions.

## 3. What is left at a single half-residue gate

Fix M even and restrict the two endpoint alphabets to residues a,b with a−b≡M/2 mod M, the marked comparison that can flip the next retained digit. The value 2C/M is then integral throughout this restricted table and reduces modulo 2 to 1[x>y]. Its rows are nested prefix indicators of the right alphabet. The exact F₂ rank is the number of **distinct nonempty prefixes** cut out by the left heights, since subtracting successive distinct prefix rows gives nonzero indicators on disjoint supports. Thus even an eligible gate only needs one comparison bit per distinct cut in a separated factorization, not one per admissible pair; when the cuts alternate there is a sharp matching lower bound. When there is only one eligible left height the rank is at most one, explaining the single-source format of the archived consecutive-prime span-42 witness without attributing that witness's arithmetic to the tensor rank.

All this respects the archive distinction between an endpoint value and the name that mediated it. On actual consecutive primes the possible ordered pairs at a depth need not form a Cartesian product of height alphabets, and the next row combines overlapping pairs; a matching theorem for the local table is not a bound on actual consecutive prime statistics or a proof of Gilbreath. A concrete test for a stronger certificate is to identify which matching edges are excluded jointly by consecutive-prime adjacency rather than by reducing individual heights.

Checked the integral cut formula and the modular rank/matching comparison for all pairs of nonempty subsets of {0,…,5}, at p=2,3,5 (11,907 comparisons).

## 4. Consecutive primes already realize a joint rank-three mod-8 carry table

Use ordered half-gaps of consecutive odd prime triples, so a pair (x,y) at start a means the actual consecutive primes a, a+2x, a+2x+2y. At M=8 choose X=(8,24,32) and Y=(4,12,28). Every Cartesian pair is realized, with the following starting primes:
```
                y=4        y=12       y=28
x=8             2593       77431      956617
x=24            113843     361111     9376793
x=32            107377     1582813    6443167
```
For each entry the closed interval from a to a+2x+2y contains exactly those three primes. Recording exact ± signs gives the half-residue matrix
```
(2C/M) mod 2  = [1 0 0; 1 1 0; 1 1 1].
```
It has rank three *on genuinely realized joint pairs*, not merely on a relaxed Cartesian set of heights. The nine pairs occur in separate windows; this is not a claim that the same joint table occurs at one site or across one prime triangle.

As a reproducible finite panel, sieve primes through 10,000,000 and keep every ordered adjacent half-gap pair with both heights between 1 and 64. For M=2,4,8,16 the largest ranks among fully realized rectangular tables on any fixed pair of complementary residue classes are respectively 10,5,3,2. Exact search uses interlacing: a rank-k submatrix of the nested-prefix comparison has k distinct nonempty prefixes, so one can select witnessing columns y₁<x₁<y₂<x₂<⋯<y_k<x_k. Equality is excluded because the two residue classes differ. Conversely such a fully realized list gives a unit lower-triangular k×k minor. Search these lists by adding y and then x, rejecting as soon as any of the required cross pairs is absent. The largest witnesses in the panel are
```
M=2:  X=(2,6,8,12,14,18,20,24,26,30)  Y=(1,3,7,9,13,15,19,21,25,27)
M=4:  X=(4,12,16,24,28)                Y=(2,6,14,18,26)
M=8:  X=(8,24,32)                      Y=(4,12,28)
M=16: X=(17,33)                        Y=(9,25).
```
Thus prime adjacency does exclude many cells, but already permits independent half-residue comparison directions. A proposed rank-one dyadic carry compression for all occurring window pairs fails on these nine mod-8 examples; a proof at the prime-2 wall would have to use how those directions can or cannot be assembled simultaneously at that wall.
