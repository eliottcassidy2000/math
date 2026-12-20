# Positive finite critical gauge at the spacing separation boundary

[Lagrange's variable-spacing gauge](https://github.com/eliottcassidy2000/math/blob/35c126642af7f3f3b04feb087eab5c5501562f3a/research/lagrange-gilbreath-crt-variable-spacing-critical-gauge.md) requires strict αβ>k+1 to absorb small-interval losses by a dimension exponent d<1. On the boundary αβ=k+1, with β=k−1+α and k≥2, this note proves **positive finite critical gauge measure for sufficiently small cap C**. Both the sibling gaps and the small-interval estimate need a separate argument. The auxiliary fixed-mass model does not impose prime adjacency or zero optimizer score.

Here γ=(2−α)/(α−1)=β, so d=1. The same gauge is
     
    g(r)=r exp((log log(1/r))²/(2 log α)) (log(1/r))^κ,
    κ=−log(β sqrt(α) C^(β+1)/(β+1))/log α.

The boundary root is in (1,17/12) for each k≥2 (substitution shows it lies even below 4/3). Thus the short-prime interval budgets of Lagrange's proof are unchanged, including the upper cover and its finite measure. Use the same trimmed lower tree and normalized probabilities: the mass of a cylinder v is O(g(s_v^β)), and every child has relative mass at most O(L s^η), where L=log(1/s), η=2−α.

## Recovering gaps with a small cap

A read cylinder at residual s is contained in a neighborhood of φ(s) of radius at most (|k c_k|+o(1)) C s^β. Indeed its first remainder is ≤C s^α and the rest of the centered read is O((C s^α)^k). After fixing the next weight x with remainder s', use child center φ(x)+φ(s'). The child radius at a parent of residual s is at most (|k c_k|+o(1)) C^(β+1) s^(αβ). The centers as functions of the prime denominator have derivative of absolute size (|k c_k|+o(1))s^(k+1). Distinct denominators differ by at least one. At equality the two powers agree, but the constants still give disjoint, separated child cylinders: for example choose C^(β+1)<1/4 and then take s small enough. Hence gaps are bounded below by a positive multiple of s^(k+1).

## The slow gauge factor pays at exactly the lattice scale

Intersect an interval of diameter r with the support of the lower measure and take the deepest common ancestor s at which multiple children are met. If r≥s^β, monotonicity is sufficient. Otherwise let z=r/s^β and write y=log(z s^(−η)); the gap gives y≥−O(1) and z<1 gives y≤ηL. The relevant denominators lie in an interval of length O(exp(y)) by the derivative and radius estimates. The elementary count for bounded y and Brun–Titchmarsh otherwise bound their number by O(exp(y)/(1+max(0,y))). Thus

    μ(I) ≪ g(s^β) z L/(1+max(0,y)).

For comparison log(1/r)=(β+η)L−y=αβL−y. Uniformly in this range, the ratio of slow factors in g(r) and g(s^β) is comparable, with positive constant factors, to L^θ, where

    θ=log(α−y/(βL))/log α.

This follows by subtracting the two squared logs, keeping the term linear in log L; the remaining log-ratio terms and the fixed log power are bounded. If y≤L/log L, then θ≥1−O(1/log L), so the slow factor pays a full L up to a constant. If L/log L<y≤ηL/2, then θ is bounded below by a positive constant, paying the possible log L loss. If y>ηL/2, the count already saves a constant fraction of L and θ≥0. Therefore μ(I)≪g(r) in every case. A single address has zero mass. This proves the positive lower bound and closes the boundary for the stated small-cap range.

No exact small-mass constant is claimed here: at d=1 the fine lattice-scale intervals no longer become negligible by the argument used in the [strict separation constant](https://github.com/eliottcassidy2000/math/blob/bcf49f5b2cab092c22fa768e7eb285988ded3ed7/research/erdos-gilbreath-variable-spacing-exact-gauge-constant.md).
