# A quantitative price for an odd collision in a prefix pool

The [arbitrary-address parity criterion](https://github.com/eliottcassidy2000/math/blob/4797ba65b57ad133e31b7fce0f10c3d6862fe286/research/hardy-littlewood-pooled-prefix-arbitrary-address-parity.md) is qualitative for signed windows. In the simpler pointwise regime, there is a useful quantitative distinction: the **weights along the two conflicting paths**, not merely their lengths, control error amplification.

Let a(t)>0 be eventually bounded above and away from zero. Let the address weights w_i>0 sum to one, with finitely many contractions α_i∈(0,1). Suppose

    limsup_{t→∞} | a(t) Σ_i w_i a(α_i t) −1 | ≤ ε < 1.

This pointwise condition can also absorb the error of a late-window read if that read differs uniformly from a(t) by a small amount. Let two finite paths P,Q have equal product of addresses and opposite parity of lengths. For a path P=(i_1,…,i_l) set

    B(P)= Σ_{j=1}^l (w_(i_j)⋯w_(i_l))^(-1),     B(empty)=0.

If m,M are the lower and upper limits and ρ=M/m, then |mM−1|≤ε and

    M−m ≤ (2ε/m) [B_ρ(P)+B_ρ(Q)],

where B_ρ inserts the factor ρ^(l−j) into the j-th summand for a path of length l.

In particular for a family with common fixed positive bounds on a, a small pointwise residual gives a linear sup-asymptotic recovery bound. This is not a rate claim for the weaker signed-window hypotheses.

**Proof.** At sequences tending to M and m, the weighted averages lie asymptotically in [m,M], so mM lies in [1−ε,1+ε]. Pass to a sequence tending to M and take simultaneous limiting values at the finitely many path nodes and at their one-step children. At each such node, if the value x is within δ below M, the exact successor weighted mean y obeys

    y−m ≤ (1+ε)/x−m ≤ (2ε+m δ)/x.

If x is instead within δ above m, then

    M−y ≤ M−(1−ε)/x ≤ (2ε+M δ)/x.

A particular child deviation is at most the corresponding mean deviation divided by its weight. Now propagate the two types of defects. The product xy at any node differs from mM by at most 2ε. If the expected value is high, start with defect D=M−x; each successor defect above m is bounded by (2ε+mD)/(w_i x). If the expected value is low, start with defect D=x−m; each successor defect below M is bounded by (2ε+MD)/(w_i x). In both cases x≥m and M/m=ρ, so
    
    D_child ≤ (2ε/m + ρ D_parent)/w_i.

Iterating from D=0 gives
     
    D_P ≤ (2ε/m) Σ_(j=1)^l ρ^(l−j) /(w_(i_j)⋯w_(i_l)).

At the shared node the two defects sum exactly to M−m, proving the bound with this weighted geometric amplification. For example, if peak and trough are already within a factor 2, each path length adds at most a factor 2 per step rather than an arbitrary scale factor. The bound depends only on a finite collision certificate and the lower/upper envelopes; no sequence of approximations to other addresses is required.
