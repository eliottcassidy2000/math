# Rule 126 even-moment gaps have a nonconstant dyadic amplitude

For the crossing law μ and panel law λ, let Y=2|X−1/2| in [0,1]. The [centered collar sign and exact boundary scaling](https://github.com/eliottcassidy2000/math/blob/40b605545a676d3e1d4a12560ad608a8f611a767/research/rule126-central-symmetric-collar-maximal-and-opening-laws.md) imply that for every real j>0 the panel law has a strictly larger j-th moment of Y. More precisely, let η=log₂ρ, with ρ=(3+√17)/2. Then

    E_panel Y^j − E_cross Y^j = j^(−η) [P(log₂ j)+O(1/j)],

where P is continuous, positive, nonconstant and 1-periodic. For the unnormalized even central moments on X, multiply by 2^(−j).

Write G(t)=H((1−t)/2), where H is the crossing excess in the centered interval. Integration by parts expresses the difference as ∫₀¹ j(1−t)^(j−1)G(t)dt. The closing law G(t/2)=G(t)/ρ for 0<t≤1/4 extends g(u)=2^(−ηu)G(2^u) from u≤−2 to a continuous 1-periodic function on the line. It is strictly positive there. The substitution s=jt then gives the stated profile:

    P(z)=∫₀^∞ e^(−s) s^η g(log₂ s−z) ds.

Indeed t>1/4 gives an exponentially small integral, and replacing (1−s/j)^(j−1) by e^(−s) for s≤j/4 costs O(1/j) after normalization: the absolute error is bounded by C e^(−s/2)(s+s²)/j by the elementary log expansion and mean-value theorem. All constants are independent of j.

To see g is not constant, take any positive dyadic t strictly inside (0,1/4). Its two endpoints in H are dyadic. The [constant-run carry bound](https://github.com/eliottcassidy2000/math/blob/0e085b4cbf63098c3af4ffe0acebf2803bf11eaf/research/euler-rule126-maximal-local-dimension-rare-switches.md) bounds one-sided measure changes at either endpoint by O((1+log(1/|h|))|h|^η). Thus G′(t)=0 there; a positive constant multiple of t^η would have positive derivative. Finally the Fourier coefficient of P at integer frequency m is the coefficient of g at −m multiplied by Γ(1+η−2πim/log 2), which is nonzero. So at least one nonconstant mode survives integration; the limit along each dyadic scale exists, but there is no single normalized limit even along positive even integers (their log₂ phases are dense).

This compares the centered absolute moments of the public Rule 126 marginal laws, not the Rule 30 center sequence.