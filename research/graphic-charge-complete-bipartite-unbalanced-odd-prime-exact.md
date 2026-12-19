# Exact charge degree for sufficiently unbalanced complete bipartite hosts

For the one-column connectivity test on K_(a,b) with 2≤a≤b, put
```
d₀=ceil((a−1)/(p−1)).
```
The sharp degree is **d₀+1 whenever b≥max(p+1,p^d₀)**. This supplies an exact odd-characteristic plateau (and an explicit finite threshold), complementing [Euler's exact binary result and odd-prime bounds](https://github.com/eliottcassidy2000/math/blob/2484b6112f133512cb59381282176501aa80a88c/research/graphic-charge-complete-bipartite-binary-sharp.md). The upper bound works for every b. The lower bound uses a full additive line of proper right-shore sums, not a separate pigeonhole assumption on every possible cut.

## The extra coordinate works uniformly

Place charges on the a−1 nonroot left sites as a zero-sum-free sequence in F_p^d₀, of length a−1, using at most p−1 copies of each coordinate vector. Put the negative total at the left root on these coordinates. On one extra line put the same nonzero charge at all right sites and the compensating total at the left root. Every proper nonempty left subset has nonzero projection to the first d₀ coordinates. If a nontrivial bond splits the left sites, that projection detects it regardless of right sites. If a bond does not split the left sites, its shore not meeting them is a single right site, whose line charge is nonzero. Thus the column passes all bond tests.

## A long right shore forces one whole line of proper sums

Suppose the ambient degree d is at most d₀. Every right-site charge is nonzero, by the singleton bond test. The number of one-dimensional directions in F_p^d is (p^d−1)/(p−1). If b≥p^d₀, at least p right-site charges lie on the same line W: otherwise at most p−1 would lie on each line, for a total at most p^d−1. Select p of those sites. Because b≥p+1 this selected block omits a right site. Nonempty subsets of the selected block realize every element of W. Indeed the first p−1 nonzero elements already realize all of W if the empty subset is allowed, by repeatedly adding a nonzero translate (a proper subset of the group F_p cannot be invariant under it). Zero is also realized nonemptily among p elements, since the p+1 successive prefix sums repeat. Hence these are all proper nonempty subsets of the large shore.

For each nonempty subset S of the first a−1 left sites and each such right subset T, S∪T is a bond shore: both S∪T and its complement meet each side of the complete bipartite graph and are connected. Its charge must be nonzero. Therefore the projection of the first a−1 left charges to V/W is zero-sum-free. The [complete-host/additive zero-sum bound](https://github.com/eliottcassidy2000/math/blob/b8ac63e4f5ef8af4aa6ebde2aad00dcbde265ad3/research/tournament-spanning-dummy-sharp-frobenius-field-degree.md) gives a−1≤(d−1)(p−1), contradicting d≤d₀. This proves sharpness.

The [K2,b line obstruction](https://github.com/eliottcassidy2000/math/blob/31ea1a5a07b60edd603bd137deb91584f5bc50f9/research/graphic-charge-sharp-degree-k2b.md) is the two-terminal prototype; the [single-hub wheel](https://github.com/eliottcassidy2000/math/blob/45edc5cbe90ec12945b29c896b1d3041ad584fa0/research/tournament-wheel-charge-degree-one-interior-vertex.md) suggests reserving a full additive direction for return; the [named Petersen contraction](https://github.com/eliottcassidy2000/math/blob/6f4831b8a563e62776a2df06dd614be02a1b1205/research/petersen-sparse-charge-all-characteristics-minor-bound.md) distinguishes additive budget from an unmarked graph count. Here the right shore forces the entire direction and the left shore pays for the quotient. This is a finite bond test, not a global descent construction.
