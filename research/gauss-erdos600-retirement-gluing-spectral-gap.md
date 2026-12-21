# A spectral distinction between the union and XOR retirement boards

[Neményi's box reconstruction](nemenyi-erdos600-ternary-retirement-exact-layer-counts.md) identifies the two shapes in the [subdouble ternary retirement classification](hadamard-erdos600-all-subdouble-ternary-retirement-layers.md). Their induced graph is taken in the ternary Hamming graph: a single coordinate can change to either other symbol. Below, the gap is the second eigenvalue of the unnormalized graph Laplacian. This is a sparse-host theorem, not a claim about unrestricted Erdős #600.

**Result.** After peeling off the independent binary axes, both types reduce to a single killed radial walk on Hamming levels 1,...,a. The killing rate at level one is exactly 3 for the union and 2 for XOR. At the same retirement layer j≥2 the union uses a=j; XOR uses a=j+1. Their gaps satisfy
```
gap(union) = [3j/(2^j−1)] [1−3/j+O(j^(−2))],
gap(XOR)   = [2(j+1)/(2^(j+1)−1)] [1−2/(j+1)+O(j^(−2))].
```
In particular their gap ratio tends to 3, not just an edge-count discrepancy. The independent axes are hypercube factors with gap 2; neither changes the displayed gap.

## Two punctured cubes and the exact seam

On a active coordinates write the common symbol as 0 and the two exclusive symbols as + and −. Both graphs have two copies of the binary cube with its origin removed. The only edges between them match the a singleton-support sites with the same support: changing one coordinate cannot link different signs anywhere else. The union also keeps the common origin, connected to all 2a matched sites. XOR omits it. This shows, in particular, that the active XOR graph is a-regular and bipartite: swap the parity convention on one shore and the seam edges also change parity. At a=2 it is a 6-cycle; at a=3 it is cubic on fourteen vertices with square faces, not a degree-three Moore graph. 

Under swapping the two shores, the odd eigenvectors vanish at the union origin when it is present. On one punctured cube their operator is L_punc+c 1_{level 1}, with c=2 from the sign change across the matching and one extra Dirichlet edge in the union (c=3). The bottom eigenvector is positive and unique by Perron–Frobenius applied to a sufficiently shifted negative Laplacian, since the punctured cube is connected. All coordinate permutations preserve the operator, so the vector is radial. For its value u_k at weight k the exact equations are
```
λ u_1 = (a−1)(u_1−u_2)+c u_1,
λ u_k = k(u_k−u_(k−1))+(a−k)(u_k−u_(k+1)),   2≤k≤a.
```
At k=a omit the last term. The radial matrix is symmetric after weighting level k by binomial(a,k) in its inner product.

To compare the even block, for XOR a mean-zero function on the punctured cube extends by zero to the full cube. Its energy increases by the squared norm on singleton sites, at most the full squared norm. The cube gap 2 therefore bounds the punctured gap below by 1. The odd trial value of the constant vector is 2a/(2^a−1)<1 for a≥3. At a=2, the XOR is C6 and has gap 1. For the union even block, use one full cube with half the usual norm weight at the origin and the usual weight elsewhere (divide both sheet energy and norm by two). The energy is ordinary cube energy, since matching edges contribute zero. Minimizing the weighted squared distance from constants can only decrease the ordinary cube variance, so the even gap is at least 2. Its odd trial value is 3a/(2^a−1)<2 for a≥3; at a=2 the value is 2 but is not attained by a constant eigenvector, so the odd gap is strictly smaller. Thus in every stated case the odd radial bottom is the entire gap. Cartesian product with the independent cube axes takes the minimum with 2.

## First quantitative correction

Set M=2^a−1 and normalize the positive bottom vector to weighted mean 1. Summing the eigen-equations with their weights gives λ=c a u_1/M; the constant trial gives λ≤c a/M. For every k≥1, summing from levels k+1 through a gives the exact flux
```
u_(k+1)−u_k = λ [sum_(l>k) binom(a,l) u_l] / [binom(a,k)(a−k)].
```
In particular u_k increases. The same sum for k≥2 is O(u_a/a²): for 2≤k≤floor(a/2), bound the numerator before λ by M u_a and use
```
sum 1/[binom(a,k)(a−k)] = (1/a) sum 1/binom(a−1,k) = O(a^(−3)).
```
Indeed the first term has order a^(−2) inside the latter sum, and the remaining O(a) terms each have order at most a^(−3). For k>floor(a/2), the binomials in the tail decrease, so its ratio to the conductance is at most (a−k)/(k+1)≤1, giving at most O(a λ u_a). Thus u_2=(1+O(a^(−2)))u_a. The first row gives u_2/u_1=1+(c−λ)/(a−1). The weighted mean differs from the range [u_2,u_a] only by the vanishing singleton fraction a/M, so u_1=1−c/a+O(a^(−2)) in the chosen normalization. The claimed gap expansions follow from λ=c a u_1/M.

## Archive connections
- [27/125 norm shells](gauss-moore-pollock-27-125-orthogonal-shells.md) compare triangle and Petersen via a graph law that changes with the underlying field; here the cubic XOR is obtained by matching punctured cubes and has an asymptotically narrow cut.
- [The Petersen slab's fixed fault profile](gauss-petersen-slab-two-lies-and-full-fixed-profile.md) treats named crossing edges as observables; here the seam's contribution is a literal diagonal potential in the odd block.
- [The 39-gap reconfiguration seam](gauss-gilbreath-39-gap-palette-exact-local-trade-components.md) has a width obstruction between comparable local moves. Here the seam is traversable, but the exact spectral price distinguishes the two gluing rules.
