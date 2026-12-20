# Exact aligned terminal parity law from two overlapping boundary pools

Write n=mK half-gaps, with K a power of two, and set L=2^popcount(m−1), R=L/2^v₂(m). Inverse Pascal takes the last K fringe parities to the K low-address pools of gap parity. In residue-color signs, those pools are adjacent products of **K+1 pooled colors** W₀,…,W_K. For iid input residue signs of mean β their law has exactly one dependence: the two boundary pools W₀ and W_K share L−R sites. All interior pools are mutually independent and independent of that boundary pair. In particular the probability that all K terminal parities are zero is exactly

    [(1+β^(2R)+2β^L)(1+β^L)^(K−1)
      +(1+β^(2R)−2β^L)(1−β^L)^(K−1)] / 2^(K+1).

The assertion for iid colors is a model calculation, not a prime-residue hypothesis.

## Named supports and replay identity

Let H be the set of binary submasks of m−1, and write S_i for the original residue sign at address i (reverse addresses for the right fringe). Define W_j=Π_(h∈H) S_(hK+j), including j=K. The gap parities factor as adjacent sign products, hence their inverse-Pascal pools are W_j W_(j+1). This identity is exact for actual prime colors and for any input law.

The boundary pools both live in residue class zero mod K. They are indexed by H and H+1, so their intersection has L−R elements: each of the R consecutive runs of H loses one element when shifted. All other residue classes are disjoint from each other and from the boundary. The boundary moments are E W₀=E W_K=β^L and E W₀W_K=β^(2R), so

    P(W₀=W_K=s)=(1+β^(2R)+2sβ^L)/4,     s=±1.

All K adjacent products are plus iff every W_j has one common sign. Multiplying the independent interior probabilities and summing over that sign proves the formula, including K=1.

## Condition on the named run endpoints

There are R boundary-only sites in each pool, with products a and b. Conditional on all these 2R sites, write W₀=aV, W_K=bV. Here V is the common product over the L−R shared sites; its conditional mean under the iid proxy is β^(L−R). Thus if a≠b the terminal-zero event is impossible. If a=b its conditional probability is

    Σ_(s=±1) [(1+saβ^(L−R))/2] [(1+sβ^L)/2]^(K−1).

More generally the derivative vector lies on the slice whose total product is ab. On that slice the mapping from (W₀,…,W_(K−1)) is bijective; under the proxy the source vector is independent with one bias of magnitude |β|^(L−R) and K−1 of magnitude |β|^L. The resulting conditional TV bound is therefore

    1/2 sqrt((1+β^(2(L−R)))(1+β^(2L))^(K−1)−1).

This bound can be loose when L=R: then the named endpoints pin W₀ and W_K, so the first coordinate of the pool-color source vector is deterministic. No uniform convergence follows from sending n to infinity along sparse high-address patterns.

The calculation combines the [boundary support spectrum](https://github.com/eliottcassidy2000/math/blob/21d769c7f3a39255d2b25d7d4ba7a599cc4bda38/research/weil-gilbreath-fringe-prime-color-boundary-spectrum.md) with the [dyadic endpoint mode](https://github.com/eliottcassidy2000/math/blob/47614301c343fdffbaf536db3cb7aa3b0c66c6c7/research/nemenyi-gilbreath-terminal-audit-prime-color-endpoint-mode.md). In a dependent prime-color law, the identities still specify the needed joint distribution of the interior and marked boundary products; multiplying their marginals is not justified.
