# Sharp second-order height at the first Gilbreath comparison layer

The [quadratic solver](https://github.com/eliottcassidy2000/math/blob/889fafcc12b5cdf86a8708186554e3230bc47e01/research/gilbreath-first-gap-comparison-height-quadratic-dp.md) found that the normalized difference from the leading height tends to the alternating orientation's central weight. Here is a proof. Put q=m+2, B=2^(m+1), M=binom(m+1,floor((m+1)/2)), with m even and tending to infinity. For the [first-comparison midpoint problem](https://github.com/eliottcassidy2000/math/blob/b672b0efa90afe8693f788226d511cf34ea26142/research/gilbreath-pascal-packet-first-comparison-height-doubles.md), the optimal sum of auxiliary vertex heights is
    U_min = B/2 + q/2 + M + O(M/sqrt(m)).
Thus the minimum common terminal integer is
    2^(m+2) + 2M + O(2^m/m).
The alternating orientation gives the upper bound exactly at B/2+q/2+M−1, though it need not minimize at finite width.

## Charge a direction change, not just a local minimum

Write w_i=binom(m+1,i)+1, Δ_j=w_(j+1)−w_j, and let ε_j=+1 for a right arrow on edge j and −1 for left. Use the minimal vertex heights v_i of the chosen orientation. An internal through vertex has one incoming and one outgoing edge; a sink has two incoming edges; a source has none. Put W=Σ_i w_i and U=Σ_i v_i. With X,Y the two incoming charges at each internal sink, exact counting of the incoming charges gives
    2U = Σ_edges w_source + 2Σ_through v_i
           + Σ_endpoint_sinks v_i + Σ_internal_sinks |X−Y|.
Indeed an internal sink pays max(X,Y); each through vertex appears once as an incoming height and once as an outgoing height. All source heights are zero.

The first term satisfies
    Σ_edges w_source = W−(w_0+w_(q−1))/2−(1/2)Σ_j ε_j Δ_j.
Average the gradient sum with its one-index shift. Away from the ends this isolates (ε_(i−1)+ε_i)Δ_i, which vanishes unless i is a through vertex. The residual shift of Δ costs at most TV(Δ) plus constant multiples of max|Δ| at the two ends. Consequently the source-weight term is at least
    W−(1/2)Σ_through |Δ_i|−O(1+TV(Δ)+max|Δ|).
Here TV means the sum of adjacent absolute differences.

A sink with both neighbors sources contributes |w_(i+1)−w_(i−1)|. For the symmetric binomial weights (two equal middle maxima), each such triple is monotone, so this is exactly |Δ_(i−1)|+|Δ_i|. Every edge contributes its gradient to such a sink unless it is an end edge, is incident with a through vertex, or its sink has another neighbor that is a through vertex. Thus the sink terms are at least
    TV(w)−Σ_through i Σ_{j=i−2}^{i+1}|Δ_j|−O(max|Δ|),
with out-of-range indices omitted. Combining the inequalities,
    2U ≥ W+TV(w)
      + Σ_through i [2v_i−(1/2)|Δ_i|−Σ_{j=i−2}^{i+1}|Δ_j|]
      − O(1+TV(Δ)+max|Δ|).

## Binomial regularity pays for the local defects

Fix a sufficiently small constant ε>0. For i within εm of the center, all gradients with |j−i|≤2 are O(ε+1/m) times w_i, by the neighboring binomial ratio (m+1−j)/(j+1). A through height is at least its incoming neighbor's weight, which is (1−O(ε+1/m))w_i in that band. Therefore every bracket there is nonnegative once ε is chosen small enough. Outside the band, dropping the positive height and summing the remaining gradients costs only O(M exp(−cm)) for fixed ε: the binomial tails at those boundaries are exponentially smaller than M, and monotonicity makes their total variation telescope. Each gradient is charged at most a bounded number of times.

Finally max|Δ|=O(M/sqrt(m)). One can multiply the binomial neighboring ratios from the peak to get a_i/M≤exp(−c k²/m) at distance k, then bound |Δ|/a_i by O((k+1)/m) in the central half; the outer part is exponentially small. The positive differences on one side of the peak are unimodal: their successive ratio is the product (m+1−j)/(j+2)·(m−2j−2)/(m−2j), decreasing wherever the numerator is positive. Reflection treats the other side. Thus TV(Δ)=O(max|Δ|). Substituting W=B+q and TV(w)=2(M−1) proves the lower bound. For the upper bound, alternate arrows from even to odd. The even charges sum to B/2+q/2, and replacing each by the larger neighbor charge at its sink adds exactly M−1 by telescoping up the increasing side. This proves the claimed asymptotic.

The mechanism is an exact [gluing correction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): defects in alternation can remove a variance read, but the same through-vertex charge pays for that removal. This is distinct from [independent phase choices](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md). The calculation optimizes the first gap-comparison layer in the integer model only, not deeper signs, apex values, or primes.
