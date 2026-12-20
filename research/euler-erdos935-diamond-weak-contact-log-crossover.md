# A weak missing-edge contact truncates the diamond logarithm

The [critical diamond law](https://github.com/eliottcassidy2000/math/blob/f919abb29a0cde0c6a17594286acaa254548bd47/research/erdos935-critical-higher-hit-constants-diamond-law.md) gives an ε⁶ log(1/ε) near-optimal volume at nine probes and three hits. Consider an explicit perturbed pulse-model deficit: add (Blambda w_1w_4) to the original deficit, where w_1,w_4 are the **two endpoint variables of the interior diamond**, measured in the earlier coordinates w=1−exp(−z), and B=4/27. This is a model perturbation, not a claim that varying the physical spacing adds this one term.

For any λ=λ(ε)>0 tending to zero, the perturbed volume is asymptotic to

    [log 2/(8640 B^6)] ε^6 · min{log(1/ε), log(1/λ)}.

Thus λ=ε^θ retains exactly min(1,θ) of the original leading logarithmic coefficient. If λ=(log(1/ε))^(−c), c>0, the logarithm is replaced by c log log(1/ε). The two endpoint variables still have the same nonuniform split-ratio law, independent of the load simplex; only the length of the surviving scale interval changes.

## Normalize by the shorter of the two scale budgets

Set b=ε/B, T=log(1/b), V=log(1/λ), and W=min(T,V), which tends to infinity. Use P=w_1+w_4 and u=w_1/P as in the diamond proof, but write

    P=√b exp(Wv/2).

Scale the two center loads by q₂=P(2−u)w₂/b and q₃=P(1+u)w₃/b, and the four boundary loads by their original weights. The center-edge load contains b/P²=exp(−Wv). The added endpoint overlap has normalized load λP²u(1−u)/b=exp(−V+Wv)u(1−u). For fixed 0<v<1 both tend to zero. All original coordinates tend to zero there: P≤exp(−T(1−v)/2), and the centers are of order √b exp(−Wv/2). Thus all higher terms already controlled in the diamond proof are negligible, and the limiting load region is the same six-dimensional simplex.

If v<0 and both center loads are positive, their mutual term diverges. If v>1, use whichever bound defines W: if W=T then P eventually exceeds two; if W=V the positive endpoint term diverges for 0<u<1. For domination, the uniform critical lower bound and the nonnegative added term bound every load by a constant and also imply

    v ≥ [log(q₂q₃)−O(1)]/W,
    v ≤ 1 + [O(1)+|log(u(1−u))|]/W.

The first bound uses the center-edge product, the second uses P≤2 or the added edge, according to which defines W. These bounds give an integrable majorant for W≥1, including the small-load and endpoint-ratio regions. The original-coordinate Jacobians are bounded on the fixed surplus simplex.

The interior Jacobian is b²W/[2(2−u)(1+u)], since dP/P=(W/2)dv. Integrate v on (0,1), the split ratio u on (0,1), and the six-dimensional load simplex, with the same four boundary factors as in the critical diamond. This gives exactly the constant in the display. Dominated convergence with bounded test functions also gives an independent uniform scale mark v, the unchanged split-ratio density, and the unchanged load law. Replacing log(1/b) with log(1/ε) changes no leading coefficient.

This isolates precisely how a vanishing marked contact truncates a logarithmic band. It neither proves an all-starts prime bound nor describes all physical perturbations of the probe design.
