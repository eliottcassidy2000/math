# A moving hard cap mixes adjacent stopped-stable jump sectors

In the [stopped half-stable staircase](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb563d5625274dba737cee19a1c4fc63bb5b6a89/sources/project03-stopped-stable-tail-fixed-cap-staircase.md), the jump intensity per unit time is κ y^(-3/2)dy (κ=1/(2√π)), and the stop T is Exp(λ), independent of the cloud. Let W be the total and J the largest jump. Fix k≥1, b₀=1/k, and suppose

    b_u=b₀+δ_u,       δ_u u^(1/(2k))→c∈ℝ.

Then

    u^((k+1)/2) Pr(W>u, J≤b_u u) → A(c)+B,

where

    A(c)=(κ/λ)^k b₀^(-3k/2) (k max(c,0))^k / k!,
    B=(κ/λ)^(k+1) ∫_{0<a_i≤b₀, Σa_i>1} ∏ a_i^(-3/2) da_i.

Under the event, the stop converges to Gamma(k+1, rate λ) with weight A/(A+B) and Gamma(k+2, rate λ) with weight B/(A+B). The first component has k jumps whose sizes divided by u all tend to b₀; for c>0 their deficits from the cap, divided by kδ_u, are asymptotically uniform on the simplex {d_i≥0, Σd_i<1}. The second component has k+1 limiting scaled jumps with the fixed-edge density in B. The selected attachments, as fractions of the stop, are iid uniforms conditional on sector, independent of sizes and stop. At c≤0 only the second component remains. This describes a moving cap **inside** the stopped stable model, not convergence of finite trees or any arithmetic object.

## Proof, keeping the deficit face separate

Condition on T=t, put η=t/√u, scale sizes by u, and truncate at ε>0 small compared with b₀. The scaled process above ε is finite Poisson, independent of the small sum V. At a fixed ε, r named jumps have density exp(−2ηκ/√ε)η^rκ^r/r! times the product size density. The cap only clips their integration box. Contributions with r≥k+2 are O_ε(η^(k+2)). For r<k−1 or r=k−1 there is a fixed gap left even if every named jump is on the cap, since (k−1)b₀<1. Chernoff with s=log(1/η)/(2ε), as in the fixed-cap proof, makes this probability O(η^p) for arbitrarily large fixed p once ε is sufficiently small. When k=1 this statement just excludes zero named jumps.

For k+1 named jumps, dominated convergence at fixed ε gives the usual density on the box at cap b₀: the hyperplane with sum one has measure zero, and V→0 in probability. Letting ε↓0 recovers the finite fixed-edge integral. For k named jumps the part with a named size ≤b₀/2 again leaves a fixed gap. On the rest the densities are uniformly bounded. First count the tuples whose named sum is already >1. In the coordinates d_i=b_u−a_i their domain is precisely Σd_i<kδ_u when δ_u>0, a vanishing simplex with exact volume (kδ_u)^k/k!. The bounded continuous density tends to b₀^(-3k/2), and its rescaled normalized law is uniform. There are no such tuples for δ_u≤0.

The remaining k-point error comes from rescue by V. Its volume for a given V is at most

    [ (kδ_u+V)_+^k − (kδ_u)_+^k ] / k!.

For δ_u≤0 this is ≤V^k/k!. For δ_u>0 expand the difference into terms const·δ_u^(k−j) V^j, 1≤j≤k. The fixed-order cumulants of V are ηκ ε^(j−1/2)/(j−1/2); thus its jth moment equals that first-order term plus O_ε(η²). Dividing the rescue probability by η^(k+1), the limsup as u→∞ at fixed t,ε is O(ε^(k−1/2)); every j<k term has an extra δ_u power and vanishes. Sending ε↓0 removes the rescue contribution without assuming independence between a near miss and the full conditioned total. This is also the step ruling out any additional boundary sector.

For domination under the exponential stop, choose one sufficiently small fixed ε. For η≤1 the same estimates give C[η^k (δ_u)_+^k+η^(k+1)] (enlarge C for intermediate η). For η>1 use probability ≤1. After multiplication by u^((k+1)/2) this is bounded by a constant times t^k+t^(k+1), since (δ_u)_+^k=O(u^-1/2). Dominated convergence applies, and biasing the exponential stop by t^k or t^(k+1) gives the two stated Gamma laws. The factorials from those clock moments cancel the Poisson label factorials, leaving just the simplex-volume factorial in A. The uniform attachment fractions follow from the conditional Poisson cloud and survive because the limits are decided by sizes alone.

For k=1 the second component is the [two-jump cap-at-one sector](https://github.com/eliottcassidy2000/math/blob/3fa2e1b0d2709d325e395ddae85ebaa77948d1a4/research/project03-microscopic-exceedance-without-a-single-large-jump.md), B=1/(πλ²), and the added thin band above u contributes A(c)=κ max(c,0)/λ. The moving-window comparison resembles the [critical shrinking mark](https://github.com/eliottcassidy2000/math/blob/a89cf6d357dcb04741f14e5166cb755445d0a64c/research/weil-project03-shrinking-mark-rare-load-finite-partition.md) only in needing a simultaneous balance: here the competing states are two *integer* jump counts. As with the [Collatz first-hit endpoint budget](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md), summing out the deficit too early would lose the boundary contribution.
