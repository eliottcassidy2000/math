# The weighted triple bound is uniform up to growing widths

With the same announced height inequality used in [the center-weighted fixed-width test](https://github.com/eliottcassidy2000/math/blob/4f1673a9632067085ebdacdcb8ddf3a656a8e81b/research/gauss-erdos935-weighted-triples-exact-all-widths.md), put
```
χ=5/3−sqrt(5/2),   λ=2−sqrt(5/2),   β=χ/(2+λ).
```
Let P(N) denote the product of primes occurring with valuation exactly one, and W=∏_(0≤i<k)(n+i). There is one constant C, independent of both n and k, such that for n≥2 and k≥5,
```
log P(W) ≥ k[β log n − log k − C].
```
In particular for any fixed ε>0 and all sufficiently large n, every 5≤k≤n^(β−ε) satisfies log P(W)≥(ε/2) k log n. This is conditional only on the same announced height input and does not establish the full requested pointwise statement.

## Keep the tested steps bounded

In each of the five width-5 through width-9 weighted partitions of the cited proof the steps are at most three. Build every interval of width k≥5 by tiling it into width five and a final width in 5–9. Therefore every local inequality has a single error bound C_0, the maximum over the three fixed steps. It applies to the actual start of each progression, whose logarithm is at least log n. The packing at every site is exactly one, and its total row weight is k/(2+λ). Summing gives the uniform site bound
```
Σ_(0≤i<k) log P(n+i) ≥ β k log n − C_0 k/(2+λ).
```

## Price the overlap only once

For p≥k at most one site is divisible by p, hence its contribution to P(W) equals the sum of its individual contributions. For p<k, the site sum can exceed the product contribution by at most (k/p+1)log p, since at most floor((k−1)/p)+1 sites are divisible by p. Thus the aggregate loss is at most
```
k Σ_(p<k) log p/p + θ(k).
```
The elementary bound Σ_(p≤k) log p/p ≤ log k+O(1) follows from
Σ_(p≤k) floor(k/p)log p ≤ log(k!) and θ(k)=O(k). For the last bound, all primes in (m,2m] divide the central binomial coefficient ≤4^m; summing on dyadic intervals gives θ(k)=O(k). Inserting this estimate proves the claim. No prime density hypothesis or residue condition on n is used in the overlap argument.

The distinction in the [exception-charging atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) is useful here: the local progression error is paid per tested row, while the only growing-width loss is the shared overlap inventory of primes <k. An arbitrary k-dependent constant in the fixed-width statement would not itself justify substituting k growing with n.
