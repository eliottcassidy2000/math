# Surviving staircase separators have a Pascal–Hermite ensemble

**Proved.** Use active sites 0,2,…,2n. First send the radius to infinity conditioned on exactly n−k escapees, with 1≤k≤n. The k remaining odd sites have the exact probability law proportional to
```
Δ(j_1,…,j_k)^2 ∏_l μ_n(j_l),
```
where μ_n is [Neményi's one-separator Pascal law](https://github.com/eliottcassidy2000/math/blob/70e6674830392b8971d81f64fc40f9d27bbe70d5/research/nemenyi-staircase-last-nearby-pascal-separator.md). In the next limit n→∞ with k fixed, center at n and divide by sqrt(n/2). The result is the k-point Hermite ensemble, with density proportional to Δ(t)^2 exp(−Σ t_l²/2). Despite the repulsion, the first exterior probability is explicit:
```
Pr(at least one remaining separator lies outside [0,2n])
 ~ [2^k/(sqrt(π) (k−1)!)] n^(k−3/2) 4^(−n).
```
The one remaining site case is k=1. This is a successive limit for the cofactor law.

## Exact moment transfer

[Hadamard's polynomial quotient](https://github.com/eliottcassidy2000/math/blob/54d672ad127b925a96ec3eb57ca564eef3cff497/research/hadamard-staircase-far-near-polynomial-quotient.md) leaves the subspace perpendicular to powers 0 through n−k of the active coordinate. Put a_i=2i and λ_i=(−1)^i binom(n,i). This subspace is exactly the vectors (λ_i f(a_i)) with deg f<k: the degree in each orthogonality test is at most n−1 and the nth alternating difference vanishes. Injectivity and dimension k finish the identification.

The reciprocal isometry sends such a vector to f(j) times the transform of λ. Indeed, (f(a_i)−f(j))/(a_i−j) is a polynomial in a_i of degree <n, so summing it against λ gives zero. For any real f,g of degrees at most n the same calculation and isometry give
```
Σ_(j odd) μ_n(j) f(j) g(j)
   = Σ_(i=0)^n [binom(n,i)^2/binom(2n,n)] f(2i) g(2i).
```
The right side is a doubled hypergeometric variable: count successes when drawing n objects from two equal classes of n. Thus the *entire* moment table through degree 2n agrees between a bounded even lattice and the unbounded odd Pascal law. It does not identify point probabilities. In particular μ_n has the exact finite variance n²/(2n−1), rather than merely the asymptotic n/2.

An orthonormal polynomial basis with respect to this common Gram table times the Pascal transform is an orthonormal frame for the remaining projection. Its k-row determinant is a constant times a Vandermonde times the k transform values. Squaring gives the law; in particular its normalizing integral Z_(n,k) (for randomly ordered sites) is exactly the normalizing integral of the k-point hypergeometric polynomial ensemble on the even lattice. More generally, integrating any mixed polynomial of degree ≤2(n−k+1) in each coordinate yields identical expectations on the two lattices: multiplication by Δ² only costs 2(k−1) degrees per coordinate.

## Hermite limit and exterior

After centering and scaling as above, the one-site Pascal local limit and Gaussian domination are in the source note. Its moments of every fixed order converge to the Gaussian moments: one can use the exact transfer and the hypergeometric mass ratio ((n−i)/(i+1))², which gives the Gaussian tail domination by multiplying ratios outward from the center. The Vandermonde is polynomial and moment bounds give uniform integrability. Thus Z_(n,k) in scaled coordinates tends to the Gaussian value Z_k=k!∏_(l=0)^(k−1) l!, by the Gram determinant and the monic Hermite norms l!, or by integrating the Rodrigues formula by parts. The normalized ensemble converges weakly.

For a fixed nonnegative integer d, the dth absolute moment of the exterior part in scaled coordinates is
```
∑_(j outside) μ_n(j) |t(j)|^d
    ~ (2/sqrt(π)) 4^(−n) n^(−1/2) (2n)^(d/2).
```
Indeed the first exterior sites −1 and 2n+1 supply this term. On either side, the ratio to the next term before the polynomial weight is ((2s+1)/(2s+2n+3))². The first subsequent term is O(n^−2) of the first. For the rest, dominate ratios by those at some fixed n₀>d+2, whose products decay faster than s^(−d−2); the polynomial weight relative to the first site is at most (1+2s)^d. This gives the asserted uniform tail comparison for fixed d.

Pin the first labeled coordinate at an exterior t. The integral over the other k−1 variables is a polynomial of degree 2(k−1) in t, with leading coefficient Z_(n,k−1). Its other coefficients remain bounded by moment convergence. Hence uniformly for exterior t, it is (1+o(1)) Z_(n,k−1) t^(2k−2). Multiply by the exterior moment and by k/Z_(n,k). Two or more exterior coordinates have negligible probability: expand or bound Δ² by a product of fixed-degree factors and use two exponentially small exterior moments. Since k Z_(k−1)/Z_k=1/(k−1)!, the displayed constant follows. Conditionally on an exterior hit the exterior site is −1 or 2n+1 with equal limiting probabilities, and the remaining centered coordinates converge to the (k−1)-point Hermite ensemble, since the leading exterior factor is independent of the other coordinates.

**Boundary.** Exact moment transfer preserves all polynomial tests of the stated per-coordinate degree but forgets on which parity, or how far outside the active interval, a separator lies. It does not give a joint growing-k limit, original prime-gap estimates, or Gilbreath.
