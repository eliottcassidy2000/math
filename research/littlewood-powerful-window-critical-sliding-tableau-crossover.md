# Exact critical crossover for the sliding-triple tableau law

Two aligned length-k windows start at 0 and k, each tested at level T. Test every intermediate window at the *critical* level c T² for fixed c>0. The [tableau volume](https://github.com/eliottcassidy2000/math/blob/6a82e649bcef6dc8a6e7ec183b622211d318c081/research/littlewood-erdos367-935-sliding-exceedance-catalan-tableaux.md) vanishes at this power, but the event has a positive tail of order T^-1 with a new exact constant. This is the critical endpoint of [the threshold-uplift rule](https://github.com/eliottcassidy2000/math/blob/bf18224c8e5006e7e44c3a81ffec606b6ad13f04/research/weil-powerful-sliding-windows-total-uplift-tableau-law.md).

The only growing sites on the minimizing face are the two central sites k−1 and k. Each has log share one, and all outer sites have zero share. Let L and R be the products of the frozen powerful parts in the left and right aligned blocks. Let M be the minimum of the frozen products in all intermediate windows, after omitting the two central sites. Then the tail is asymptotic to

    H · T^-1 · E_Q[ √(LR) exp(−D/2)(1+D/2) ],
    D = (log(c LR/M))_+,

where H is the two-site Euler factor and Q is the prime-by-prime square-root tilt on those two central sites, retaining the outer marks, as in [the general boundary-face law](https://github.com/eliottcassidy2000/math/blob/5cd54693ea3385c403a5d7b8c4a6888a5763ce2e/research/littlewood-powerful-window-boundary-face-tilted-constant.md). For triples, L=B₀B₁, R=B₄B₅, and M=min(B₁,B₄). The statement is in natural density, not a pointwise bound.

## The two-site geometry

The aligned constraints imply total share at least two. If the total is exactly two, all positive shares must belong to every intermediate window, whose intersection is exactly the central pair. The aligned constraints then force the pair of shares to be (1,1). This proves the claimed singleton face also when k=2.

Write y₁,y₂ for the central log values minus log T. The constraints at fixed outer marks are

    y₁ ≥ −log L,     y₂ ≥ −log R,     y₁+y₂ ≥ log(c/M).

Put v₁=y₁+log L and v₂=y₂+log R. Under the unnormalized transverse density (1/4)exp(−(y₁+y₂)/2), this gives √(LR) times the mass that two independent rate-1/2 exponentials have sum at least D. The Gamma survival is exp(−D/2)(1+D/2). The fixed shifts by log c appear unchanged in the transverse cone proof: they translate its inequalities at constant scale, and for domination one can enlarge the original cone by a fixed translation on the growing coordinates. The marked kernel consequently gives both the exact constant and the conditional law.

At c≥1, M≤LR, so the expectation simplifies to

    c^(-1/2) [ (1+(log c)/2) E_Q √M
                         + (1/2) E_Q(√M log(LR/M)) ].

All expectations are finite by the strict exponential margin in the boundary-face proof (or by the preceding identity at c=1 with nonnegative terms). Thus the high end of this crossover contains a log c factor with coefficient H E_Q √M/2; the critical endpoint is not obtained by substituting zero in a tableau volume. Given the outer marks and a hit, the sum v₁+v₂ is the rate-1/2 Gamma(2) variable truncated below D, and the split v₁/(v₁+v₂) is uniform and independent of that sum.
