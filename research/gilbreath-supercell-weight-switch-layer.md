# When the power weight outruns the cell, the zero sits just before the exact switch

[The cell-scale profile](https://github.com/eliottcassidy2000/math/blob/f8ceb3f483b73659be04e82939837cb439f8472f/research/gilbreath-curvature-zero-cell-scale-weight.md) treats p/k→a∈(0,∞). In the next regime p/k→∞, the signed-tail zero has a logarithmic boundary separation from the **actual moving switch**, not from the nominal half-cell. At the switch itself the fraction of the atom needed for balance tends to zero on the same scale; compare [Hadamard's fixed-p half-atom law](https://github.com/eliottcassidy2000/math/blob/7dfbc946ab0e509cf1bcb053e9f72cb1afe5650c/research/hadamard-gilbreath-switch-mid-atom-weight.md).

On cell k let d be the exact switch total, J its slope jump, and A=−sΔ''(s)>0. Put Λ=ps/d, which is asymptotic to p/k. For p/k→∞ the unique smooth zero D₀ satisfies
```
p log(d/D₀) = log(pJ/A) + O(k^(−1)+exp(−cΛ)),
Λ(d−D₀)/s = log Λ + o(1).
```
Here c>0 is an absolute constant for all sufficiently large k. More precisely, for bounded real b and cuts D=d exp(−[log(pJ/A)+b]/p), the signed tail divided by Jd^(−p) converges uniformly to 1−exp(b). Thus offsets separated by O(s/Λ) around the zero, though much shorter than a cell, change its sign at order one in that normalization.

## Smooth tail and first marked jump

From [the smooth curvature expansion](https://github.com/eliottcassidy2000/math/blob/fb09712c39ee079f38681b55d9080526adf9cc69/research/gilbreath-corner-ledgers-phase-resolved-tail.md), away from the jumps one has −G''(U)=(A/U)(1+O(1/k)) uniformly over U≥sk. Integrate against U^(−p) to obtain
```
N_p(D) = (A/p) D^(−p) [1+O(1/k)],
```
with relative error uniform even for growing p. For any cut D in the first smooth branch, the jump contribution is
```
P_p(D) = J d^(−p) [1+O(exp(−cΛ))].
```
Indeed, the j-th later switch is at least d+c₁sj and its jump is at most a constant times J. Summing (1+c₁sj/d)^(−p) for j≥1, split at j≈d/s: up to that point there is geometric decay exp(−c₂Λj), and beyond it a power-tail integral gives O((k/p) exp(−c₃p)).

The displayed profile follows by subtraction. The proposed cuts are in the first branch for all large k since log(pJ/A)/Λ→0, and increasing the cut strictly increases the smooth signed tail. Solving the same relative estimates at its unique root gives the log equation. The ordinary distance form uses pJ/A=Λ[1+O(1/k)] and (log Λ)²/p→0. Centering at the nominal half-cell can give an error much larger than the root-to-switch separation if p grows fast enough; use d itself.

## Atom fraction and the cut-resolved budget

Cut at d excluding the atom. The required fraction to balance the raw tail is
```
ϑ = A/(pJ) [1+O(k^(−1)+exp(−cΛ))] ∼ 1/Λ.
```
For a potential empirical transfer, dividing the signed-tail error by D^(−p) near the smooth zero demands o(1/p) accuracy to distinguish b-offsets of constant size: J(d/D)^(−p) is of order A/p there. In the [exact cut-resolved identity](https://github.com/eliottcassidy2000/math/blob/4701ee60ac3b7ff1410d59ee14f0cc67bbb4367e/research/euler-gilbreath-cut-resolved-stability.md), sufficient separate errors are therefore o(1/p) in the right slope, o(D/p²) in the marked residual value, and o(D^(−p)/p) in its weighted residual tail. A paired right secant of step h=o(s/Λ) has bias o(1/p) from smooth curvature O(1/k), provided its increment is known to o(h/p). This is a deterministic resolution target, not a construction of a prime residual with those errors.

The exact switch acts like the named missing degree of freedom in [root-perspective recovery](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb); distinguishing fraction of mass from mass itself parallels [separate marked versus aggregate arithmetic charge](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md); the vanishing later-jump bank is an exact positive-tail comparison unlike replacing ordered prime labels by a random wheel. The model here is the Gaussian coefficient atlas only.
