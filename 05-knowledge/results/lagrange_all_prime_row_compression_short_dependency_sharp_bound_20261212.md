# Short local dependencies are exactly what allow a large all-prime row bill

2026-12-12. The [depth-preserving row compression](lagrange_marked_return_depth_preserving_row_compression_20261212.md) gives r rows at one prime, and up to kr across k primes. [Weil's computational boundary](https://github.com/eliottcassidy2000/math/commit/4b94847d058dc22f5ec9c91ccd0d30d860397e6a) treats the general selection problem. There is a sharp improvement when no short local dependencies are allowed. This concerns marked linear return charts, not realizability by pure tournament signs.

Let the rational row rank be r. At each of k chosen primes, reduce the original rows in their **own** lattice R_p/pR_p. Suppose every set of fewer than g rows is independent there, with 1≤g≤r+1 (g=1 makes no restriction; g=2 says no zero row). Then a single subset of at most
```
                     max(r, k(r−g+1))
```
original rows preserves the whole row lattice, and hence every precision, at all k primes. This is sharp as a uniform bound if the primes can be chosen sufficiently large. With different local lower bounds g_p, the upper bound is max(r, Σ_p(r−g_p+1)). In particular if every row is locally nonzero the bound is max(r,k(r−1)), rather than 1+k(r−1) from choosing a common first pivot.

## Bound by essential rows

Take any inclusion-minimal common spanning subset S. Each element of S must be indispensable at some prime, otherwise one could drop it. In a local rank-r matroid this means the row is a coloop of the restriction to S (it occurs in every local basis of that restriction). If |S|=r there is nothing to prove. Otherwise S contains a local circuit, of size at least g. No member of that circuit is a coloop, and the circuit occupies at least g−1 dimensions. Thus at most r−g+1 rows can be coloops at that prime. Charging each indispensable row to one witness prime gives the claimed bound. For computation, deleting any redundant row until none remain already achieves the bound; no global matroid optimization is needed for this guarantee.

## Sharp simultaneous bank

Write c=r−g+1. If kc≤r, a common full-rank bank of r rows already hits the bound. Suppose kc>r. Label kc rows by (i,j), with i a prime index and 1≤j≤c. At prime p_i, assign its own c rows to the distinct standard coordinates of a c-dimensional complementary space. Put every other row in a core space of dimension g−1, using distinct Vandermonde rows
```
                       (1,t,t²,…,t^(g−2)).
```
Use zero core rows when g=1. The chosen prime can be large enough to supply all the t values. Any g−1 rows are independent: take the independent core rows together with the disjoint standard coordinates. The local rank is r because (k−1)c≥g−1. Each row tagged i is indispensable at prime p_i, being the sole source of its designated complementary coordinate. CRT realizes all these reductions by a single integer row bank. Its local row lattice is the full free lattice at each listed prime, so first-digit loss and full depth-preserving loss are the same in this example.

Thus dependencies are not a secondary cost in this dictionary. If a common bank needs many rows, every local observer must pay with a small circuit; ruling out such circuits reduces the worst-case number of physical return tests.
