# A multiscale prime-power obstruction at the five-site edge

For fixed odd A≥1 and fixed r≥2, put q=A p^r with p a growing odd prime. Every non-reflected shortest five-site tie has

    Δ = 4h/3 − s  ≳_(A,r) p^floor((r+2)/4),    h=(q−1)/2.

Thus the [previous p-scale obstruction](https://github.com/eliottcassidy2000/math/blob/7d4a8cea3c7cfc17553cd1219989219c8653fccd/research/euler-pascal-five-site-fixed-prime-power-edge-gap.md) grows to p² for r≥6, to p³ for r≥10, and so on. In the endpoint branches alone the [marked four-factor bound](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md) still gives the sometimes stronger p^ceil(r/4). The improvement comes from preventing the two even slots and the odd-slot sum from simultaneously spending the same first p-adic digit.

## One odd digit retains nearly the whole valuation

Write k=floor((r+2)/4)≥1, so r≥4k−2. Suppose on a sequence Δ=o(p^k). The known upper capacity implies |Δ|=o(p^k). The endpoint branches contradict the four-factor bound, so we are in the central-2 branch. Orient its two even slots as in the [sub-square-root quantization](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md), with

    R=q−2d>0, T=6b−q, H=3T−R∈{14,16,…,28}, W=H−8R−36<0.

Pass to a constant H subsequence. By the quantitative profile |R|,|T|,|W|=o(p^k). The integers R,T are nonzero, so v_p(b),v_p(d)<k for large p, and the ledger identity gives 18(a+e)=12q+W. Hence also v_p(a+e)<k.

There are two cases, using p eventually larger than all the fixed constants. If either b or d is divisible by p, exactly one is: a common factor would give p|H. If p|d, then R≡0 and W≡H−36 is nonzero mod p. If p|b, then T≡0, R≡−H and W≡9H−36 is again nonzero mod p. Thus a+e is a p-adic unit in either case. The trace mod p^r gives p^r|abde (the central digit is 2), and at most k−1 of the required valuation sits on b,d. One of a,e is therefore a unit and the other is divisible by p^(r−k+1). If neither even digit is divisible by p, then v_p(ae)≥r directly; since v_p(a+e)<k, one odd valuation is at most k−1 and the other at least r−k+1. In all cases the highly divisible odd digit, z, has

    2z/q = 2j/(A p^(k−1))

for some integer j. The residual grouping is a concrete [same-frame p-adic filtration](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the off-diagonal conditions must be compared with the actual sum, not an independent coarse slide.

## Its rational precision contradicts the central trace polynomial

Let u=2a/q and v=2e/q. Their sum is 4/3+O((|Δ|+1)/q). From the normalized trace equation and 6P=Hq−4RT, as in the quantization proof,

    f_H(u) = O((|Δ|+1)²/q),  f_H(X)=3H X²−(4H+24)X+36.

For v use f_H(4/3−v) with the same error, or multiply it by 3 for integral coefficients. Indeed the even magnitudes differ from q/6 and q/2 by O(|Δ|+1); all other normalization errors are at most O((|Δ|+1)²/q). Since Δ=o(p^k) and r≥4k−2, the relevant polynomial value is o(p^(−2(k−1))). Evaluating a fixed integral quadratic at 2j/(A p^(k−1)) gives a rational number either zero or at least 1/(A²p^(2(k−1))) in absolute value. It must therefore be zero.

For H=14 through 26 neither root is rational. For H=28 the roots of f_H are 1/3 and 9/7; the quantitative profile forces u→1/3, v→1, so the only possible rational values for the tagged digit are 1/3 (a tagged) or 1 (e tagged). Neither can equal 2j/(A p^(k−1)), as the denominator is odd and 6j or 2j cannot equal it. This contradiction rules out all o(p^k) sequences, proving the asserted uniform lower constant for fixed A,r. The conclusion is about formal carry words; it does not assert an attaining sequence, a square-root obstruction at all powers, or prime-gap behavior.
