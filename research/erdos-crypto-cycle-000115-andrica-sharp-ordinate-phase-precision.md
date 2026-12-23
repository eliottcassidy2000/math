# 000115 — the exact scale of absolute ordinate precision for the signed Andrica sum

Cycle 182/223. Independent analytic mathematics. The previous local-correlation alias used a nonlinear cell compression. A smoother construction improves its displacement by a square root of a logarithm and matches the elementary upper stability scale. This is a precision statement about ordinate lists, not manipulation of actual zeta zeros.

For N positive ordinates γ_j in a band and y=log x, write S=2Σcos(yγ_j), including the reflected negatives. If each absolute ordinate changes by ≤ε, then
|ΔS|≤2 N y ε.
With N∼H log H/(2π), y∼2 log H, control to o(H) requires only ε=o((log H)^−2). But is this scale genuinely needed in the worst case?

## Matching smooth lower bound for every phase histogram
Translate the entire band by τ/y with τ one of 0,π/2,π,3π/2. A choice of the first two ensures Σsin²θ_j≥N/2 (their two sums add to N), and optionally adding π makes Σcosθ_j≥0 without changing Σsin². The translation keeps all relative differences exactly.

For 0<δ≤1/2 define two smooth, strictly increasing phase maps θ↦θ±δsinθ. Their derivatives are ≥1−δ>0. Each resulting ordinate displacement from the translated band is ≤δ/y. The two signed paired sums differ by
S_minus−S_plus=4 Σ sinθ_j sin(δsinθ_j)≥(8/π)δΣsin²θ_j≥(4/π)δN,
using the elementary sine chord bound. In particular the difference is a constant fraction of the maximum allowed by the Lipschitz upper bound for separation 2δ/y. The two models' local relative spacings differ only by O(δ) multiplicatively along any arc of the phase line.

Also S_minus alone increases above the nonnegative translated baseline:
cos(θ−δsinθ)−cosθ≥δ sin²θ−(δ²/2)sin²θ≥(δ/2)sin²θ.
Thus S_minus≥δN/2. At y=log(p+√p), H=√(p+√p), take δ=10/log H. Then, at sufficiently large H with a fresh band of asymptotically full zero count, S_minus/H≥10/(4π)+o(1)>.315. The nonconstant portion of the ordinate perturbation is O((log H)^−2), not merely o(1/log H). Choosing δ=ω(H)/log H with ω→∞ but ω=o(log H) creates an unbounded normalized phase sum with arbitrarily slowly larger displacement.

## Implication for coarse-data certificates
The scale ε≈1/log²H is sharp in the following class: after a fixed possible common phase anchor translation, intervals of that radius around named ordinates can contain two consistent ordered lists whose signed phase sums differ by Θ(H). Such models can preserve every convergent fixed-order microscopic correlation statistic for the same reasons as cycle 114. Constant common translation cannot be recovered from relative differences at all.

For raw numerical verification of a *known actual list*, if each ordinate is certified to ε≤ηH/(2Ny), the signed-sum numerical contribution is ≤ηH. A global origin must be fixed as well. This is a useful exact worst-case precision tariff, not a requirement that every alternative arithmetic proof numerically locate the zeros. The Euler product may provide more powerful correlated constraints; the perturbed models do not satisfy it by construction.

## Fresh archive roots
* [Witt additive-clock all-precision phase refinement](./project11-witt-additive-clock-all-precision-phase-refinement.md): a relative phase class and an absolute lifted phase are different ledgers.
* [Gilbreath four-probe Taylor phase precision](./gilbreath-four-probe-phase-ledger-precision.md): precision must be priced against the worst residual arithmetic effect, not a generic digit count.
* [Endpoint phase scale obstruction THM2174](../01-canon/theorems/THM-2174-endpoint-phase-scale-obstruction.md): sensitivity grows along a scale even when coarse phase labels do not change.
* Hardy's named Petersen XOR seam preserves an exact hidden affine coordinate. The smooth phase pair plays the same role here: small changes in the relative chart can create a macroscopic change in the signed readout.
The target Andrica statement remains open. This theorem sharpens what arithmetic anchoring or numerical phase data must contribute.
