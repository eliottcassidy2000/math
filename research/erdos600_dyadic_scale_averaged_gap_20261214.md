# Erdős #600: normalized gaps cannot be summable across size scales

Let F_b(n) be the largest edge count at order n when every edge lies in at least one and at most b triangles. For n≥3 let
```
g_b(n)=F_(2b)(n)−F_b(n),   a_b(n)=F_b(n)/n².
```
For b=1, g_b is precisely the first adjacent-cap gap in [Erdős #600(i)](https://conjectures.io/problems/erdos600-erdos-600-parts-i). For all fixed b≥1,
```
Σ_(n≥3) g_b(n)/(n F_b(n)) = ∞.
```
More precisely the dyadic sum of the shell means of log(1+g_b/F_b) dominates log(1/a_b(X)) up to O(1), when summed through X=2^(K+1)−1 for K→∞. Also for every ε>0 there are arbitrarily large n with g_1(n)>n^(2−ε). These are unconditional scale-average and limsup statements, **not** the conjectured divergence at every sufficiently large order.

## The volume-preserving scale map

Replace each vertex of an extremizer at order m by two independent twins, replacing each old edge by all four cross edges. A new edge over xy has exactly twice the number of pages of xy: each old common neighbor contributes its two twins. This keeps every new edge covered and doubles the cap. Add an isolated vertex if necessary. Hence
```
F_(2b)(n) ≥ 4F_b(floor(n/2)).
```
This is a different move from the [fixed-order clone/delete calculation](https://github.com/eliottcassidy2000/each-problem/blob/59d6c744725e9f310ce3eca34ed7a501c52228f9/erdos-600/one-clone-one-delete-exact-gap.md): it pays no singleton deletion cost, but it changes the order.

Put L(n)=log(1/a_b(n)), m=floor(n/2). Taking logarithms gives
```
log(1+g_b(n)/F_b(n)) ≥ L(n)−L(m) + 2 log(2m/n).
```
The last term is O(1/n), including at odd sizes. In the uniform measure on the integer shell [2^j,2^(j+1)), the map floor(n/2) pushes forward **exactly** to the uniform measure on the preceding shell: every parent has two children. Denote shell means by E_j. Summing from j=3 to K therefore gives
```
Σ_(j=3)^K E_j log(1+g_b/F_b) ≥ E_K L−O(1).
```
The Ruzsa–Szemerédi fixed-cap upper bound F_b(n)=o(n²), recorded in [Erdős's original discussion](https://www.renyi.hu/~p_erdos/1987-28.pdf), makes E_K L tend to infinity. Since log(1+x)≤x and 1/n is comparable to the uniform-shell weight 1/2^j, this proves the asserted divergent sum.

If a prefix estimate is desired, the shell mean E_K L differs from L(2^K) by O(1): monotonicity gives F_b(n)≥F_b(m), and choosing m vertices at random out of an n-vertex extremizer, retaining only edges with a surviving triangle, gives F_b(m)≥[(m)_3/(n)_3]F_b(n). For the expectation, choose one witness triangle ahead of time per edge; afterward keep the entire triangles that survive, so every retained edge is still covered, with no increase in any book. The ratio of normalized densities for comparable m,n is bounded in both directions.

## A direct consequence on the order of the biggest gaps

Suppose for some ε>0 that g_1(n)≤n^(2−ε) for all sufficiently large n. The doubling inequality with n=2m implies
```
a_1(m)−a_1(2m) ≤ g_1(2m)/(2m)² ≤ (2m)^−ε.
```
Iterate from m, sum the geometric series, and use a_1(2^j m)→0. This makes F_1(m)=O_ε(m^(2−ε)), contradicting the Ruzsa–Szemerédi lower bound of m^(2−o(1)). Thus limsup log(1+g_1(n))/log n = 2.

In fact the same tail calculation for arbitrary fixed b and any starting large m gives
```
Σ_(j≥1) g_b(2^j m)/(2^j m)² ≥ a_b(m).
```
The inequality holds on every doubling ray. For general b the gap g_b is a sum of b adjacent-cap gaps, so at least one of those gaps has the corresponding nonsummability relative to F_b(n); this step does not single out each summand.

## Missing input

Neither the averaged logarithmic inequality nor the tail inequality controls exceptional sizes. A simple numerical model can place all decreases of a nonincreasing normalized density on sparse shells and keep long plateaus. The fixed-order surgery and this scaled surgery see complementary obstructions: one requires a good deletion/donor pattern, the other sees only density loss across sizes. Resolving #600(i) requires pointwise input that rules out long local flat regimes for real extremizers.
