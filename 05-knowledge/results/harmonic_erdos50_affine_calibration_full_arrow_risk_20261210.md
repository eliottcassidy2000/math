# Full arrow risk after removing an unknown affine drift

December 10, 2026. [Shannon's polynomial calibration parity](https://app.slack.com/archives/C0CR5PHT4LR/p1796895685198849) identifies which no-jump rays separate, but leaves packets containing jumps open. For **four equally spaced views**, after quotienting arbitrary affine calibration, the full equal-prior wrong-arrow probability is
    Θθ(d³ log(1/d)/log log(1/d)).
The error is neither the O(d) total jump probability nor the exponentially small exact-view Pell error. It is an overlap of two-jump paths with a thin one-jump strip.

## Exact quotient coordinates

Take Qx=(x₀−2x₁+x₂, x₁−2x₂+x₃) and m=e^(−d). The forward projected path starting at stationary height X is X F₀ plus the jump contributions; the reversed path uses R₀ and reversed contributions. A jump's amplitude at the first later sample lies in [m,1], and a one-jump packet has density θe^(−θd) dλ/λ in that interval. Directly:
    F₀=(1−m)²(1,m),  R₀=(1−m)²(m,1);
    F₁=(m−2,(1−m)²), F₂=(1,m−2), F₃=(0,1);
    R₁=(1,0), R₂=(m−2,1), R₃=((1−m)²,m−2).
These are vectors multiplying X or the respective edge amplitude. The two no-jump rays are distinct for all d>0. Every positive-jump packet is absolutely continuous in this quotient: already the initial height and any one jump amplitude vary continuously and have independent direction vectors for small d. Thus singular no-jump pieces make no contribution to overlap.

## Upper bound: only a one-jump strip can meet a two-jump packet

Write L=log(1/d) and truncate initial heights in both explanations at M=C L/log L. A sufficiently large C makes the discarded probability O(d⁴), by the exponential-moment bound in the [two-view arrow proof](harmonic_erdos50_two_view_dickman_time_arrow_20261210.md). Also discard configurations with three or more jumps on either side, costing O(d³). Each remaining shared point has between one and two jumps in each explanation. As d→0 the forward jump directions tend to v₁=(−1,0), v₂=(1,−1), v₃=(0,1), and the reversed ones to −v₁,−v₂,−v₃. Since all surviving jump amplitudes are 1+O(d) and baseline contributions are O(d²M), the sum of the forward and reversed integer counts times v_j must vanish: it is an integer vector of size o(1). This says the three total edge counts are equal. With total two to four and at least one on either side the only option is one count on each edge, split as two jumps versus one.

The one-jump support has area O(d³M), being the sum of one length-O(d) amplitude segment and one length-O(d²M) baseline segment. The opposite two-jump density, with its jumps on distinct edges, is bounded uniformly: the two jump directions have determinant bounded away from zero, their unconditioned amplitude densities are bounded, and integrating the independent initial height cannot increase the bound. There are finitely many edge patterns. The overlap is O(d³M)+O(d³), proving the upper bound.

## Lower bound: exploit the full stationary tail width of the strip

Choose forward jumps on edges 1 and 3, and reverse one jump on edge 2. We have F₁+F₃=R₂+(0,(1−m)²). In the reverse packet let λ range over a central fixed fraction of [m,1], and let X range from 1 to M'=c L/log L for small fixed c. The image Z=λR₂+XR₀ has area ≍d³ M' because the determinant of R₂,R₀ is −2(1−m)². The reverse packet density on this parallelogram is ≍θ f(X)/d², where f is the stationary density. The lower bound f(X)≥exp(−Oθ(X log(2+X))) from the two-view proof makes it at least a fixed positive constant when c is small.

For any such Z and any forward initial height in [1,2], solve for the two forward jump amplitudes in directions F₁,F₃. Both are λ+O(d² M'), so they stay in [m,1], and the forward density there is also bounded below by a positive constant by integrating over these initial heights. The common parallelogram has area ≍d³ M', proving the lower bound. The logarithmic factor is exactly the extent of the stationary-density strip on which the one-jump density is still at least the two-jump density.

For three equally spaced views the affine quotient has dimension one and the two no-jump rays coincide. Their scales tend to the same number after the natural d² normalization, so the no-jump laws approach each other in total variation (continuity of scale changes in L¹ for the stationary density). Since jump probability is O(d), the quotient Bayes error tends to 1/2. Thus the fourth view changes the affine-calibrated error from chance to the explicit thin-packet scale above. Both results are for the affine-invariant quotient experiment, not for a known prior on the nuisance coefficients.
