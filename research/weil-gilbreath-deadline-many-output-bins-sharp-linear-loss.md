# The sharp uniform-prior loss across many logarithmic output bins

For the [nested deadline suffix model](https://github.com/eliottcassidy2000/math/blob/f48106ec5861f9bed4f9d021f913ac087872061c/research/gilbreath-deadline-channel-exact-capacity-and-jacobi-spectrum.md), fix a positive log span L=log(b/a). Given a deadline Q∈[a,b], observe U uniform on [0,Q]. Quantize U with one initial cell [0,a) and k equal log-width cells above it, of width δ=L/k. Keep the **same** deadline prior before and after observing the quantizer. If B denotes its output, then
     
    sup_prior [I(Q;U) − I(Q;B)] = δ/e + O_L(δ²).

In particular **1/e** is the sharp leading coefficient at every fixed positive span. This is strictly larger than the independent [single-bin coefficient exp(1−e)](https://github.com/eliottcassidy2000/math/blob/2a1a3643eb71d0a2ece91352b45447d94b0b4fe5/research/gilbreath-output-compression-exact-single-bin-minimax.md). No input deadlines are removed, so this is also distinct from the quadratic error for selecting an input menu at its best prior.

## Exact upper bound and the penalty for its use

Put r=exp(δ)−1. Reconstruct U uniformly in the cell reported by B. Its conditional divergence given Q is from the terminal partial cell only: if the deadline covers fraction t of a cell [A,A(1+r)], it is

    J(t)=r t log(1/t)/(1+r t).

The endpoints have value zero. Maximizing gives −log t=1+r t and J(t)=r t=W(r/e), where W is the positive real inverse of z↦z exp(z). In particular the supremum loss cannot exceed W(r/e). More precisely the chain rule gives the equality

    I(Q;U) − I(Q;B)
      = E[J(t)] − Σ_j P(B=j) D(P(U|B=j) || uniform_in_cell_j).

Indeed I(Q;U)−I(Q;B)=I(Q;U|B). The chain rule for relative entropy with the reference uniform conditional measure yields the identity cell by cell. The first term is the [uniform-reconstruction calculation](https://github.com/eliottcassidy2000/math/blob/7950b51b143483a14bbac97cb564f79259378c62/research/gilbreath-deadline-output-uniform-prior-compression.md); the subtraction is the penalty that can prevent pointwise sharpness from implying worst-prior sharpness. The first cell is uniform and pays no penalty.

## A single global prior that nearly saturates the bound

In cell j choose only the one deadline at fraction t solving −log t=1+r t. Give it mass

    w_j=2(k−j+1)/(k(k+1)),  1≤j≤k.

Thus its average reconstruction cost is exactly W(r/e). To price the penalty, let h=k−j, let R_j be the ordinary length of the cell, and let g denote the unconditional density of U. In cell j, g has two values differing by d_j=w_j/Q_j. All later deadlines contribute a constant floor in the cell; earlier deadlines do not contribute. Its mean density gbar_j is at least

    [h(h+1)+2t(h+1)]/[k(k+1)b].

The first term comes from later mass and the second from the part of the current deadline in the cell. With D≤χ² by log z≤z−1, the weighted divergence in that cell is at most

    R_j t(1−t) d_j²/gbar_j.

Inserting d_j≤2(h+1)/[a k(k+1)] gives

    R_j t(1−t) d_j²/gbar_j
      ≤ (4b/a²) R_j t(1−t) (h+1)/[(h+2t)k(k+1)].

For fixed L, the optimized t is bounded away from zero for all k≥1. The ratio (h+1)/(h+2t) is uniformly bounded. Summing lengths R_j=b−a bounds the total penalty by O_L(1/k²), not O_L(log k/k²). Consequently the maximum lies between W(r/e)−O_L(1/k²) and W(r/e); W(r/e)=δ/e+O(δ²). The decreasing endpoint weights are important: equal weights give a harmonic upper bound on the penalty because the last cells lose their later-deadline floor. The one decreasing prior works for the entire partition; separately maximizing in each cell would not prove this result.

## Interpretation and archive links

- The [tournament spectral-simplex audit](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/01-canon/theorems/THM-134-schur-concavity-dichotomy.md) highlights that equal geometry need not imply a flat optimizing measure. The counterweight here is the later-deadline mass floor, not a spectral identity.
- The [signed endpoint cocycle](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/01-canon/theorems/THM-2162-signed-endpoint-cocycle-and-bv-component-split.md) separates the unchanged base and the marked cells where an error is paid. Here only the terminal cell pays reconstruction cost, but the marginal divergence in every positive-width cell must still be subtracted.
- The [Keller interpolation audit](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/01-canon/theorems/THM-3525-level-five-degree243-separability-and-discriminant-square-class.md) distinguishes retaining an aggregate from reconstructing missing detail. In this model the marginal loss is first-order even when the average posterior within each reported cell is nearly uniform.

**Scope.** Equal logarithmic output bins in a supplied continuum suffix law, with the worst prior ranging over all available continuum deadlines. The lower bound uses one explicit permitted deadline in each cell, so it also holds on any finite bank including those points. It says neither that all output quantizers have this leading constant nor that the actual prime-gap heights obey the suffix law.
