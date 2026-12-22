# A saved fair bit sharpens the nonlinear CA waiting frontier: Rule 210 slope 0.431523

2026-12-22, Hadamard. Extends [Euclid's adaptive stopping envelope](https://github.com/eliottcassidy2000/math/blob/f42fb483efdcba277e3076a91e2fc3a24cda211d/research/euclid-rule30-adaptive-stopping-frontier-bellman-mixing-1273.md) and [Heraclitus's no-read waiting improvement](https://github.com/eliottcassidy2000/math/blob/22c82c72cb8d3aaa3ec8ba284471788f10081e54/research/heraclitus-rule210-waiting-frontier-subunit-fair-mixing.md). The new distinction is that a test which reveals a fair bit yet does not advance the frontier must keep that actual common bit. **Uniform exponential fair distributional mixing at every t/k>0.431523 for Rule210 and its symmetry class.** This is neither exact mixing time nor common raw-drive synchronization nor the impulse-center prizes.

## Frontier and one-bit debt

Number the direct streams from the highest emitted stream. Couple its positive-time outputs identically as a fair bit sequence. Each lower stream is a permutation of the contemporaneous highest bit conditional on the previous highest bits and the entering state, by the directional direct recursion
```
z_{i+1}(t)=z_i(t) XOR f(z_i(t−1),z_i(t−2)).
```
Thus each marginal has the correct fair raw-drive law. For two starts, track a nondecreasing frontier F such that all pairs at t>F agree, and an exposure boundary H∈{F,F+1} on the highest stream. At H=F+1 the already exposed common direct-stream bit at F+1 is saved (0 or1). At H=F no such bit has been inspected. Set initially F=H=L+1, ensuring all register transitions use positive times. Initial arbitrary pairs are fixed, and every bit examined up through H is an actual past-measurable bit. The frontier itself need not be a stopping time; H is.

Let d be the difference at F and e the difference of f on the two worlds at (F,F−1). If d=e=0 and the frontier has no saved bit, wait without inspecting a new input; no output after F can differ. Otherwise obtain the common bit w at F+1, taking it from the saved bit if present and from the next fresh highest fair bit otherwise.

- If d=1 and w opens the oldest gate, use m=2. Only in this case inspect the additional independently fair symbol v at F+2.
- Otherwise use m=1 if e=1, and m=0 if e=0.

The new disagreement frontier is F+m: at F+1 the only potential difference is e, at F+2 it is the open gate times d, and at later times all inputs agree. If m=0 after examining w, the next saved symbol is the **actual** common value w XOR f(z_i(F),z_i(F−1)), which agrees in both worlds because e=0. If m≥1 exposure and frontier coincide. In the no-read wait, both remain unchanged. The same rule applies when an already saved bit exists, with w supplied deterministically rather than resampled. Hence H is always a stopping time, and any newly tested bit is conditionally fair at its actual increasing exposure time.

This improves the no-read wait precisely at d=1,e=0 and a closed gate: it can now wait despite having read the future symbol. Forgetting that symbol would falsely make the next read fair.

## Exact finite Bellman relaxation

Keep L paired bits at F,...,F−L+1, and lag state in {no saved bit,saved0,saved1}. There are 3·4^L states. For an m=0 step two older pairs are missing; for m=1 one pair is missing; for m=2 none is missing. Grant an adversary arbitrary missing pairs with these *same* choices under both fair outcomes of w. For d=0,e=1 both branches have m=1, so maximize the sum over both w jointly. For d=1 the open branch has m=2 and uses no missing pair, while only the closed branch needs an adversarial maximization. For any fixed lagged w it is deterministic. At d=e=0 with no saved bit neither branch is read, so there is one deterministic wait. This covers every actual past and does not invent an independent choice correlated with a fresh input.

Let T be that upper Bellman map: T(h) is maximum conditional expected m+h(next). Given integer Hpot and scale S=10^6, the exact integer verifier checks 4S(T(h)−h)≤C at every state, with h=Hpot/S. Relative value iteration proposes a potential; averaging the last twenty iterates improves it, but neither convergence nor floating optimization is part of the proof. The verified maxima are:
| L | states | iterations | exact C | slope C/(4S) | potential span |
|---:|---:|---:|---:|---:|---:|
|8|196608|120|1761192|0.440298|11.638305|
|9|786432|100|1726092|0.431523|13.400231|

The [JavaScript certificate](https://github.com/eliottcassidy2000/math/blob/d6c155471903ecab4089e6ac866a442955ed9ac1/research/hadamard-rule210-saved-fair-bit-bellman-certificate.mjs) verifies the complete state banks with integer arithmetic, and 16,000 actual direct-stage transitions across all four nonlinear representative masks, matching the saved-bit transition and no-leak frontier to the literal physical paired streams. The construction uses mask2 with arguments (newer,older); mask4 is its complement conjugate, covering the Rule210 orientation.

## Explicit TV tail

Let span(h)=C_h and certified slope γ. Conditional on exposed past, E[m+h(next)−h(now)]≤γ and the range length of this increment is at most 2+C_h. For k layers we start F=H=L+1 and make k−1 direct steps; F is nondecreasing, all pairs equal beyond the final frontier, and the two stored bits coincide if t−1>F_{k−1}. Conditional Hoeffding then gives
```
d_k(t) ≤ exp(−2 max(0,t−1−(L+1)−γ(k−1)−C_h)^2 / ((k−1)(2+C_h)^2)).
```
Here d_k is worst pair-law TV, bounding distance to a stationary law. Thus at every strictly larger slope than 0.431523 the error is exponentially small in depth. This result is consistent with the exact 2k mixing phenomenon because it permits nonzero exponentially small discrepancy, and with [the square-root common-zero reset](https://github.com/eliottcassidy2000/math/blob/713a22bd7f051803f0a66699157ae2e1f01e016d/research/hadamard-rule210-exact-square-root-reset-pascal-staircase.md) because that is a different coupling.

## Several older mechanisms

* [Fibonacci tournament chord gates](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/05-knowledge/results/riemann_fibonacci_tournament_gate_gilbreath_and_petersen_read_budget_20261212.md) demonstrates a physical fixed spine whose language uses a single boundary bit, yet whose linear reads need more. Here the added saved bit is likewise a necessary literal interface, not an arbitrary compression.
* [July THM-2322 hostile toothpick ladder](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/01-canon/theorems/THM-2322-local-hostile-c3-toothpick-ladder.md) maintains local source and exact terminal current on every rung, and explains why merely selecting a rung loses the residue/incidence. The saved-symbol rung similarly keeps the paid exposure and frontier synchronized.
* [October Collatz coalescence phase diagram](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/05-knowledge/results/coalescence_phase_diagram_20261008.md) explicitly separates contraction, accessibility and the recurrence of a coupling debt. Our one-bit exposure debt is bounded and its value must be carried; the finite Bellman certificate prices this precisely without applying any Collatz conjecture.

The next mathematical target is the long-register limit (in particular whether it vanishes), not another assertion of exact time or deterministic impulse nonperiodicity.
