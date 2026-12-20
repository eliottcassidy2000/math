# Sub-square-root central ties have only eight possible limiting splits

In the [five-site nonreflection problem](https://github.com/eliottcassidy2000/math/blob/c8021dac8a59eab19b83ed69f2b6be10ce9c752b/research/pascal-five-site-composite-sharp-capacity-threshold.md), write q=2h+1, s=b+d=a+c+e>h for a word (a,−b,c,−d,e), and Δ=4h/3−s. The [central-2 factor strip](https://github.com/eliottcassidy2000/math/blob/e260d3573c2afceb7a266c82f4c02bb974576910/research/euler-pascal-central-factor-strip-square-root-gap.md) has a sharp square-root gap. Outside that strip, the central large-slot split seemed to be free on an interval. At any gap o(sqrt q) it is instead discrete:

**Theorem.** Along every sequence of central-2 non-reflected ties with Δ=o(sqrt q), after reversal so b/h→1/3 and passage to a subsequence, a/h converges to

    u_H = (2H+12−2 sqrt((H−3)(H−12)))/(3H),
    H = 14,16,18,20,22,24,26,28.

Only H=28 gives a rational value, namely u=1/3. None of these limiting possibilities is claimed to occur. Moreover for any fixed odd A≥1, every non-reflected five-site tie in base q=A p with p prime has Δ≥c_A sqrt q for sufficiently large p. This last statement does not require the word to lie in the factor strip.

## Reinsert the bounded residue after scaling

For c=2 write R=q−2d>0, T=6b−q, P=8bd−q(b+d), and H=3T−R. These are named even-slot offsets, not interchangeable after reversal. Direct multiplication gives

    6P = Hq−4RT,       H = 2(9b+d−2q).

The [near-edge profile estimates](https://github.com/eliottcassidy2000/math/blob/47e6e7f2e108beb690a82454fc82820fb9e6c096/research/euler-pascal-five-site-capacity-rigidity-profiles.md) give R,T=O(|Δ|+1) in the stated orientation. Thus RT/q→0 in a sub-square-root sequence. The central-2 trace condition is

    P ae = 2q(ab+de−bd).

At the edge, b/h→1/3, d/h→1 and a/h→u, e/h→4/3−u, u∈[1/3,1]. Because ae is comparable with q², P/q stays bounded. The integer H is even and bounded; take a constant subsequence. Taking limits in the trace comparison gives

    H = (12−8u) / [u(4/3−u)].

This function decreases from 28 to 12 on the closed interval and is strictly decreasing in its interior. Solving the quadratic gives the displayed roots including the provisional possibility H=12, u=1. For the remaining eight even H the radicands are 22,52,90,136,190,252,322,400, so only the last is square.

## The bottom integer is impossible without a square-root cost

Put k=a−d+2 so e=b−k, retaining the marked offset between the two large slots. Then ae−(ab+de−bd)=k(2−k), so

    (P−2q)ae = 2q k(k−2).

For H=12, T=(R+12)/3>0, and P−2q=−2RT/3<0. Thus k(k−2)<0 with k integral, forcing k=1. The equation becomes RT·ae=3q. But ae is of order q² at this edge and R,T are positive integers. This is impossible for large q. In particular no sequence approaching the u=1 central profile does so with gap o(sqrt q), regardless of whether it lies in the factor strip.

## Fixed prime cofactor rules out every other sub-square-root branch

Suppose q=A p with fixed odd A and p→∞. For the central branch the same offsets satisfy |R|,|T|=o(p); R>0 and T is odd hence nonzero. Reducing the exact trace modulo p then gives p|ae, because b,d are units mod p (ignore the finitely many p dividing 6). Hence along a subsequence one of a,e is a multiple jp of p for a fixed integer j, as both lie between 0 and h. Its normalized limit is the rational number 2j/A. By quantization this could only be 1/3 or 1 from H=28, but neither can equal 2j/A for odd A. The excluded H=12 case was the other rational boundary split. If the bounded odd digit were at an endpoint, the [endpoint offset allocation bound](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md) already gives Δ+1≫p from the nonzero marked offsets. The three-profile theorem excludes any remaining digit near the edge. This contradicts every sub-square-root sequence at fixed odd cofactor, proving existence of c_A>0.

The proof uses the [atlas's named residue-slot principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) to convert an asymptotically free real split into a finite integer test. It is a formal carry result, not a claim about prime adjacency or minimal periods outside length five.
