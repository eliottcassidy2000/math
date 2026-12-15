# A second dyadic channel raises the compulsory cubic mesh span

For H consecutive gaps, let g_i be their nonnegative half-gap values and let T be the ordinary mesh spacing. The full dyadic distance sweep places all pairs with odd index gap in one channel, and all pairs of index gap 2 mod 4 in another (if there is only one channel both constraints still hold). If every named distance in each channel has a distinct bin, then, writing n=floor(H/4),
    
    2 Σ_i g_i ≥ T(9n³−3n) = (9/64−o(1)) T H³.

The left side is the prime span for actual half-gaps. The [one compulsory channel argument](https://github.com/eliottcassidy2000/math/blob/8566c337690ea5ea869bdf0d1a3cdda87c118531/research/gilbreath_row_zero_mesh_cubic_span_barrier_20261215.md) gives 1/8 in place of 9/64. The improvement comes from retaining how the two channels use the **same** gap values.

## The low-height bottleneck

Discard at most three final sites, retaining 4n sites split into index classes 0,1,2,3 modulo four, each of size n. At a cutoff x≥0, let a_j(x) count entries in class j no greater than x. Among those low entries, the a₀a₂+a₁a₃ pairs all use the gap-2-mod-4 channel, and all their distances are at most x. Therefore

    a₀a₂+a₁a₃ ≤ floor(x/T)+1.

Using (n−a)(n−b)≥0 gives a+b≤n+ab/n. Let E(x), O(x) be the numbers **above** x in the even and odd groups. Then
    
    E(x) ≥ n−a₀a₂/n,     O(x) ≥ n−a₁a₃/n.

For 0≤x<T(n²−1) both right sides are nonnegative, so their product is at least n²−a₀a₂−a₁a₃, hence at least n²−floor(x/T)−1. Integrating the survival counts gives
    
    Σ_(i even,j odd) min(g_i,g_j)
      = ∫ E(x)O(x) dx
      ≥ T n²(n²−1)/2.

This is the mass loss that the one-channel triangle inequality leaves out.

## Charge the first channel

The 4n² even-to-odd distances occupy distinct bins. Their sum is therefore at least T(4n²)(4n²−1)/2. Exactly,
    
    Σ_(i even,j odd) |g_i−g_j| = 2n Σ_i g_i − 2 Σ_(i even,j odd) min(g_i,g_j).

Insert the second-channel lower bound on the minima. The result is 2n Σ_i g_i≥T(9n⁴−3n²), proving the claim.

For comparison, the single-channel constant 1/8 is sharp on arbitrary positive gap tapes. With u even sites and v odd sites, put T(i+1) on even site i, 0≤i<u, and T(1+u(j+1)) on odd site j, 0≤j<v. The cross distances are exactly the successive multiples T,…,uvT, and when u,v differ by at most one the span is (1/8+o(1))TH³. This tape is not a consecutive-prime construction and need not separate the other channels. It shows why a strictly stronger constant requires another restriction.

The stronger constant does not change the exponent ceiling H=O(sqrt(log X/T)) for positive-proportion full sweeps. It is independent of depth and gives no conclusion about nearby-only sweeps, modular residues, or the leading-one conjecture.
