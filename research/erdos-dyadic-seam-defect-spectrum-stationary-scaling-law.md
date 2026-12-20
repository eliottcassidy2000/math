# The near-miss spectrum has a stationary scaling law

Let N(R) count the marked scaled near misses in the [stabilized prefix spectrum](https://github.com/eliottcassidy2000/math/blob/ec3071429d4fbed6803124bcf06deb3ff5da2af0/research/erdos-dyadic-seam-stabilized-near-miss-spectrum.md), counted with multiplicity. Thus a marked prefix of length p ending in B contributes (3/2)^p T with T its positive finite ratio u/v. [Euler](https://github.com/eliottcassidy2000/math/blob/ac6a981b9dbd67b73e0514c2f231d3e94b8262c9/research/euler-omission-near-balance-finite-prefix-spectrum.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/195f475cc8e6a47f960860f3db180f6efb43bc00/research/gauss-erdos-omission-rescaled-seam-defect-spectrum.md) independently obtain the spectrum and its power exponent, up to fixed normalization. Here is the asymptotic along each scaling ray, not just the exponent.

Set λ=3/2 and α=log(2)/log(λ). There is a single distribution function F, defined below, such that
```
lim_{k→∞} 2^(−k) N(λ^k r) = G(r) = (3/2) Σ_{j∈Z} 2^j F(r λ^(−j)).
```
This holds whenever every argument r λ^(−j) is a continuity point of F, hence away from at most countably many r. The positive finite function G obeys G(λr)=2G(r). Equivalently the limiting power-law coefficient G(r)/r^α is multiplicatively periodic. This statement does not assert that the periodic coefficient is nonconstant.

## The distribution F

Let a normalized nonnegative row evolve by independent fair A,B choices, using
```
A(u,v,w)=(4u,6v,v),       B(u,v,w)=(v,4(u+w),4u).
```
There is a unique stationary normalized row. To see this without a black-box mixing result, note that B^5 has every entry positive, with minimum 16 and maximum 320. For two positive rows X,Y, the componentwise ratios after applying a nonnegative matrix with no zero columns are weighted averages of the old ratios; they stay in the old ratio interval. On applying B^5 each column's weights share at least 16/320 times the common probability weights Y_i/ΣY_i. The ratio interval's width therefore contracts by at least a factor 19/20. After the first all-B block the ratio bounds are uniform for normalized starting rows, even on the simplex boundary. Independent nonoverlapping five-letter blocks are all B with probability 1/32, so the image diameter of the simplex contracts in mean at a geometric rate. For a two-sided fair tape use the nested images from successively longer pasts; their diameter tends almost surely to zero. The unique point gives the stationary law, and the same contraction couples all three named finite starts to it.

Take one additional, forced B update of that stationary row, and let F be the distribution function of its first/middle ratio. The invariant region and switch bound in [the sharp-gap proof](https://github.com/eliottcassidy2000/math/blob/b9cada8995c95b1a149f7222ce1cca1d53c3307c/research/shannon-erdos-omission-sharp-near-balance-dyadic-gap.md) place F on [1/10,3/2]. Each marked start enters the region once the initial exceptional rays are left; the all-B block suffices. Thus every mark's length-p prefix, uniformly sampled conditional on a last B, has ratio law converging to F. The vanishing fraction of undefined ratios may be discarded. In particular the definition of F does not depend on a selected starting mark.

## Summing the scales

There are 2^(p−1) length-p prefixes ending in B for each of three nonzero starts. Put p=k+j. The p shell, divided by 2^k, tends to (3/2) 2^j F(r λ^(−j)). No shell with j>log_λ(10r) ever contributes, by the deterministic ratio lower bound. Negative j are summably dominated by (3/2)2^j, independently of k. This proves the sum by dominated convergence and permits the index shift for G(λr)=2G(r). The negative tail with r λ^(−j)≥3/2 has F identically one, giving positivity and an explicit computable truncation error.

The same stationary law gives an exact small-defect probability for a fair two-sided word. Write θ=δ/[6(1−δ)]. For δ<2/5,
```
Pr(0<D≤δ) = Σ_{j≥1} 2^(−j−2) F(θ λ^j).
```
The disjoint suffix events are B A^j B and the preceding ratio distribution conditional on that first B is F. When θ<1/10 the value at θ/λ is exactly half the value at θ, since the newly included j=0 term is zero. This is a reference-host law and does not resolve either unrestricted Erdős problem.
