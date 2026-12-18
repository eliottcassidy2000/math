# Gilbreath deadline menus: geometric optimum, faster selection, sharp log-bin loss

This extends the [sparse-menu path rule](https://github.com/eliottcassidy2000/math/blob/e73337bf26ef264e99e4cd217b6c895ae9abd841/research/gilbreath-deadline-capacity-sparse-menu.md) and its [nested-channel capacity formula](https://github.com/eliottcassidy2000/math/blob/f48106ec5861f9bed4f9d021f913ac087872061c/research/gilbreath-deadline-channel-exact-capacity-and-jacobi-spectrum.md). The results concern available masses in the deadline model, not a law for actual prime gaps.

## Scale-free edge and its curvature

Write t=log q. The first edge from zero has weight 1, independent of its endpoint. For positive endpoints a<b with d=log(b/a)>0, their edge weight depends only on d:
 
    W(d)=(1-exp(-d)) exp(-d/(exp(d)-1)).

This follows by substituting b=a exp(d) into the secant formula. Define W(0)=0. Put x=d/2 and L=log W. Then

    L'(d)=d exp(d)/(exp(d)-1)^2 = x/(2 sinh(x)^2),
    W''(d)/W(d)=L'(d)[L'(d)+1/d-coth(x)].

The bracket multiplied by 2x is x²/sinh²(x)+1−2x coth(x)<0, since x<sinh(x) and x coth(x)>1. Thus W is strictly increasing and strictly concave.

## The optimal continuous menu and the discrete speedup

Let D=log(q_max/q_min). For k≥2, if every intermediate mass is allowed, the exact best k-deadline capacity is

    log(1+(k−1)W(D/(k−1))).

Indeed the k−1 positive gaps sum to at most D. Monotonicity and strict Jensen give equality exactly at the endpoints and equal log gaps (geometric masses, not arithmetic masses). For D>0 both endpoints can also be used without loss in the discrete problem for k≥2: moving the first deadline down or last up only increases its incident positive gap. The full continuum supremum is log(1+D/e).

For discrete masses t_a≤t_b<t_c≤t_d, concavity gives the anti-Monge inequality

    W(t_c−t_a)+W(t_d−t_b) ≥ W(t_d−t_a)+W(t_c−t_b).

To see it, compare equal-length increments when their left endpoints differ by t_c−t_b versus t_d−t_b. Adding the previous-layer value to each predecessor preserves the inequality. In the exact-length dynamic program the smallest maximizing predecessor is nondecreasing with destination: if a later destination preferred an earlier predecessor, both candidates would have been feasible at both destinations, and the inequality would make the earlier predecessor at least as good at the earlier destination. This contradicts its smallest-maximizer rule. Computing the midpoint destination first and restricting both recursive predecessor ranges accordingly takes O(m log m) per layer, hence O(k m log m) real arithmetic/comparisons instead of O(k m²). With fixed anchors one may restrict jumps to single anchor-to-anchor segments and run the same monotone search within each segment. No exact floating-point comparison is asserted.

## A sharp small-bin constant

A positive coarse edge of log width d has fine-menu total weight at most d/e, by Jensen or integration of 1/(e q). Its exact worst-case log ratio (supremum over subdivisions) is therefore

    R(d)=log((d/e)/W(d))
        = log(x/sinh x)+x coth x−1,   x=d/2.

Equivalently R(d) is the KL divergence of density exp(y)/(exp(d)−1) on [0,d] from the uniform density 1/d. The tilted density is what uniform arithmetic mass becomes in log coordinates. This gives a mechanistic appearance of 24: the quadratic cost is half the variance coefficient of a uniform log coordinate (1/12), not an unrelated coincidence.

In fact R(d)≤d²/24 for every d. Its derivative with respect to x is 1/x−x/sinh²(x)≤x/3: the equivalent inequality (1−x²/3)sinh²(x)≤x² follows from the power series, whose x⁴ coefficient cancels and whose higher coefficients are negative (successive coefficients in sinh²(x) have ratio 4/[(2n)(2n−1)] at degree 2n). Integrating from zero proves the bound. Since R(d)=d²/24−d⁴/960+O(d⁶), the coefficient 1/24 is sharp for an edge.

Thus the original first/last-in-each-log-bin compression loses at most δ²/24 nats, improving δ²/8. Every edge that skips original points has log width at most δ; the initial edge is unchanged. Fine/coarse ratios are bounded edge by edge, then summed. The overall coefficient also cannot be uniformly lowered for this first/last rule over unbounded log span: take many bins with arbitrarily dense points from their left boundaries to arbitrarily near their right boundaries. The gaps between consecutive bins tend to zero, and the ratio of fine to coarse total tends to (1+Nδ/e)/(1+N W(δ)); send N to infinity, then δ to zero.

For the *optimal* continuous k-menu at fixed D, with n=k−1, the loss from the full continuum is D³/[24(e+D)n²]+O_D(n⁻⁴). This follows from W(d)=(d/e)exp(−R(d)). It is not a guarantee for every fixed input prior or evidence toward the leading prime-difference conjecture; it isolates what can be saved once a nested safe-suffix law has actually been supplied.

Numerical sanity checks (not needed in the proof): 6,600 quadrangles satisfied the inequality; divide-and-conquer and brute transitions agreed on irregular menus of sizes 2–66 with 2–18 layers. At log widths 0.4, 0.2, 0.1, 0.05, R(d)/d² is respectively 0.0415007, 0.0416250, 0.0416563, 0.0416641.
