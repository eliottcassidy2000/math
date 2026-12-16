# Nearly linear branch alphabet with dyadic two-color hinges

The [truncated shared-wheel sieve](https://github.com/eliottcassidy2000/math/blob/e78b39d8737c7b87a0d36dcecf5ef61e9f57d47b/research/gilbreath-layered-square-root-branching-truncated-sieve.md) gives a square-root branch alphabet with all layer sizes growing regularly. Its only quadratic cost comes from changing the common endpoint spacing. Keep the spacing constant on each dyadic epoch of layer indices and put **two** endpoint colors, rather than a full growing layer, at the first layer of each new epoch. The histories can still branch at every block and every old color can still connect to every new color. This yields, off the sparse hinge layers,
```
m_j = floor(c j / log j)
```
for sufficiently small fixed c>0, with the same exact limit L, the same prescribed block-mask schedule, the same one omitted residue per prime, and the same local depth-b first hits as before. For each large N,
```
shared addresses = O(N²/log N),
log(number of N-block prefixes)
   = N log N − N log log N + (log c−1)N + o(N).
```
The storage entropy bound by endpoint vectors matches the displayed leading and second terms at this storage order. The loss of layer width at the hinges is explicit; this does not assert m_j≈c j/log j *at* those layers, or yield consecutive primes.

## Both sides of a spacing change cost only linear many wheel exclusions

In the original [layered construction](https://github.com/eliottcassidy2000/math/blob/421f2049875a1f57a2a2f1f987bd1530ab10c8/research/gilbreath-complete-layered-shared-origin-near-linear-storage.md), a physical address after q of the u marks has color offset
```
((u−q) r δ_old + q s δ_new)/u.
```
When the spacing is constant this set has O_b(max(m_old,m_new)) distinct values for each physical position. When it changes with a two-color endpoint layer, the crude product bound is itself at most 2 max(m_old,m_new). Thus the **whole transition**, not just a typical branch or just its endpoint, has O_b(max(m_old,m_new)) address expressions in either case. Away from the starting point, expression slopes in the central mark are q∈{1,…,b}, so each expression excludes at most one central-mark class at a prime p>b. The first address is inherited from an already admissible endpoint.

For epoch [2^h,2^(h+1)−1] choose a single spacing divisible by the fixed 3Kb and by the product of primes through a constant times the largest planned alphabet in this epoch **and the next epoch**. The next-epoch look-ahead is only a constant-factor cost. Choose the constant large enough that on every transition both spacings kill all color perturbations at primes up to the O_b(max(m_old,m_new)) address-expression bound, after division by u|b. Below that cut only the existing small-wheel baseline is seen; above it the number of forbidden classes is strictly smaller than p. In the first entering transition a finite prefix can be joined to a two-color layer by the same bound; initialize it separately before going into the asymptotic tube.

Consequently the truncated inclusion-exclusion lemma applies with D_j=O_b(c j/log j), while the cumulative prime ceiling from counting the shared physical addresses is Z_j=O_b(c j²/log j). Their logarithms are comparable for large j, so log of the length of a sufficient search window is O(D_j log Z_j)=O_b(cj). The spacing perturbation has logarithmic size O_b,K(cj) as well (even O_b,K(cj/log j) by Chebyshev's bound for the primorial). Choose c small and put the whole layer in the same (sqrt 2)^j deficit tube. This preserves strict doubling and the exact normalized limit, with all wheel omissions shared.

## Information count

Every transition, including a hinge, stores O_b(j/log j) addresses. Sum over j, giving O(N²/log N). All choices in all layers remain independent, so the prefix count is the product of layer sizes. Replacing regular sizes by two at dyadic hinges loses only O((log N)²) in log count. Summing log(cj/log j) gives the stated entropy; the fixed finite prefix is immaterial.
