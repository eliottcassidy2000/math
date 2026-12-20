# The central-2 factor strip has a sharp square-root capacity gap

In the five-site strip (a,−b,2,−d,e) with e=b and a=d−2, the [factor-board theorem](https://github.com/eliottcassidy2000/math/blob/5dd4028aff6de2a21ac61ee05948a9931a7b2a61/research/pascal-composite-shortest-antidiagonal-five-site-families.md) gives (8b−q)(8d−q)=q(q+16). For shortest non-reflected words in this strip, the distance from the asymptotic capacity ceiling obeys

    4h/3−(b+d) ≥ c sqrt(q)

and the sharp limiting lower constant for Δ/sqrt(q) is 4/(3 sqrt(3)). An explicit infinite sequence attains this constant. The result is specific to the factor strip; the [central capacity profile](https://github.com/eliottcassidy2000/math/blob/47e6e7f2e108beb690a82454fc82820fb9e6c096/research/euler-pascal-five-site-capacity-rigidity-profiles.md) allows more general words with e not equal to b.

## The remainder cannot vanish

The factor-board equation and digit bounds are symmetric in b and d, so for the following size calculation call the larger magnitude d. Put T=4q−8d and R=24b−4q. Then T≥4 and the two factors are 3q−T and (q+R)/3. In particular
     
    q(3R−T−48)=RT.

Both T and R are positive: T≥4, and the factor identity gives R=q(T+48)/(3q−T)>0. All marks are integral. Thus RT≥q. If Δ=4h/3−(b+d) is sublinear in q, the [quantitative edge profile](https://github.com/eliottcassidy2000/math/blob/47e6e7f2e108beb690a82454fc82820fb9e6c096/research/euler-pascal-five-site-capacity-rigidity-profiles.md) gives R,T=O(|Δ|+1), because the two even magnitudes are within O(|Δ|+1) of q/6 and q/2. The [uniform upper edge](https://github.com/eliottcassidy2000/math/blob/c8021dac8a59eab19b83ed69f2b6be10ce9c752b/research/pascal-five-site-composite-sharp-capacity-threshold.md) already bounds negative Δ by a constant. Therefore q≤RT=O((Δ+1)²), proving the stated square-root exclusion. Outside a fixed neighborhood of the edge the lower bound is automatic.

In fact T and R are multiples of 4. Since q is odd, K=3R−T−48 is a positive multiple of 16 by qK=RT. To find the sharp limiting constant it suffices to consider sequences with Δ/sqrt(q) bounded. The bounds just proved give R,T=O(sqrt(q)); then K=O(1), T=3R−O(1), and RT≥16q, giving liminf T/sqrt(q)≥4 sqrt(3). The ledger identity Δ=(3T−R−16)/24 consequently gives liminf Δ/sqrt(q)≥4/(3 sqrt(3)).

## An exact family at that scale

Take odd A≥7, k=3A−16, B=(A−1)/2, q=Ak, d=Bk and b=A(Bk+2)/(3A−4), as in the factor-board construction. Here the residual parameters simplify to

    T=4k,     R=4A,     3R−T−48=16.

Indeed Bk+2=(3A−4)(A−5)/2, so b=A(A−5)/2. The gap is exactly

    Δ = (4A−26)/3.

Since q=3A²−16A, Δ/sqrt(q)→4/(3 sqrt(3)). Both residual factors really grow at the square-root scale. This complements the [endpoint offset obstruction](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md) but does not constrain a general central or endpoint word at this same rate. It is about formal carry words, not prime gaps.
