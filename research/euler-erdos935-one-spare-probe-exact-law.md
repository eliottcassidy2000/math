# One spare fixed probe has exactly two horizon jumps

In the separated single-pulse model, take r≥2 required hits, separation δ>0, and exactly one spare fixed probe: k=r+1. The [horizon lattice theorem](https://github.com/eliottcassidy2000/math/blob/5f1cdcacdea2a8326f615a18fbb921ea7be2a410/research/hadamard-erdos935-separated-probe-jump-lattice.md) leaves two possible jumps, and both occur. Put s=exp(−δ). The optimum rare-event coefficient is

    0                        if L<(r−1)δ,
    s^(r−1)                  if (r−1)δ≤L<rδ,
    s^(r−1)(2−s)            if L≥rδ.

Thus the second jump has size s^(r−1)(1−s), and the fixed optimum then stops increasing. The adaptive coefficient from the [separated-probe theorem](https://github.com/eliottcassidy2000/math/blob/00038d42648cce2bc88a24b32438c0b9e3d8b5b2/research/hadamard-erdos935-separated-rare-square-confirmation-probes.md) is s^(r−1)(2−exp(−(L−(r−1)δ))) once the first horizon fits. It increases until meeting the fixed design at rδ, and strictly exceeds it thereafter. This is exact for the limiting pulse coefficient, not an estimate for every finite starting block.

## Why the spare point buys no fractional window

A successful r-subset of r+1 probes can omit one endpoint, giving either the first r probes or the last r probes, or omit one interior probe, in which case its spanning interval is the entire schedule. If either endpoint-omitting set is eligible, the whole-span event adds nothing: covering the whole span covers that eligible set. If neither is eligible, there is at most one distinct spanning event, whose coefficient is at most s^(r−1). That value is attained by placing r probes consecutively with gaps δ and omitting the spare if desired.

Both endpoint-omitting sets are eligible exactly when all r consecutive gaps are at least δ, which requires L≥rδ. Write a and b for the outside gaps and H for the sum of the r−2 inside gaps (zero for r=2). The union coefficient of the two events is

    exp(−H)[exp(−a)+exp(−b)−exp(−a−b)].

It strictly decreases in each gap, so all gaps must be δ for optimality among schedules with both windows. This gives the third branch of the formula and proves the jumps and plateau. The exact r=2, k=3 law is the smallest instance. For a pulse coming from j marked squares, make the substitution δ↦jδ and L↦jL in the exponents, with the same physical jumps and a prefactor 1/j!, under the higher-layer hypotheses of the cited result.
