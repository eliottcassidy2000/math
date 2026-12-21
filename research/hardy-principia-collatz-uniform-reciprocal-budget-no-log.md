# Nonrepeating Collatz prefixes have a bounded reciprocal budget

This removes the logarithm in the [one-fiber](https://github.com/eliottcassidy2000/math/blob/921070423677c9778279745e799caab855c7b8e1/research/shannon-collatz-critical-prefix-one-inverse-fiber.md) and [fixed-depth inverse-fiber bounds](https://github.com/eliottcassidy2000/math/blob/8f0e20657a169ab032e5e8ef90c251620c98359f/research/hardy-principia-collatz-multistep-inverse-fiber-density.md). The new move is to choose the depth as a function of the **height scale**, not of the time horizon. [Principia's inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) is a read-only input. This is a conditional repetition test, not the Collatz conjecture.

**Theorem.** In any positive shortcut Collatz prefix with no repeated state, the number of odd inputs ≤X is O(X^(203/204)), uniformly in both the seed and the length of the prefix. Consequently the sum of reciprocals of those odd inputs is bounded by an absolute constant, independent of the seed and the prefix.

**Proof.** Write U for the map from one odd input to the next, fix X≥16, and use r=floor((log₂ X)/4), m=floor(5r/3). Discard at most r final odd inputs of the prefix. The remaining inputs x have distinct U^r(x), since all these endpoints belong to the same nonrepeating prefix and occur at distinct chronological positions. Let A be the total halving valuation from x to U^r(x), so the r odd steps occur within A shortcut steps.

- If A≤m, the first m parity bits of the seed x include at least r ones (the orbit may be continued beyond the prefix for this bit-counting test only). Each m-bit word represents precisely one residue class modulo 2^m, by the usual two-lift parity argument. Under the uniform distribution on the 2^m words, the fraction with at least r ones is ≤2^(−r)(3/2)^m, by summing 2^(number of ones). Consequently there are at most (X+2^m)·2^(−r)(3/2)^m such x≤X. Since 3^17<2^27, this is O(X·2^(−r/51)) = O(X^(203/204)).
- If A>m, the affine formula is U^r(x)=2^(−A)(3^r x+C), with C/2^A≤(3/2)^r−1: the summands are bounded by 3^(q−1)/2^q for q=1,...,r since each of the last q valuations is at least one. Here A>5r/3; therefore every endpoint is at most X(3/2^(5/3))^r+(3/2)^r. The first term is O(X^(50/51)) using 3^17<2^27, and the second is O(X^(5/34)). Distinct positive integer endpoints give the same upper bound on the number of remaining inputs in this case.

The dropped r are negligible. On each dyadic shell, sum reciprocals by the count at its upper edge times the reciprocal at its lower edge. The resulting geometric series converges, proving the absolute bound. This uses no prior claim about the proportion of integers that converge, nor any estimate on the minimum inverse path.

**Consequence.** Let m_T be the odd count in T shortcut steps. Before a repeat, the exact logarithmic product and log(1+u)≤u give
```
log₂(x_T/x_0) ≤ m_T log₂3 − T + O(1)
```
with an absolute constant. In particular T−m_T log₂3 ≤ log₂ x_0 + O(1) on every nonrepeating prefix. An unbounded positive parity deficit forces a repeat, without a logarithmic margin. It does not force entry into the known cycle; no arbitrary orbit is shown to meet the hypothesis. The exponent 203/204 is a convenient elementary choice, not asserted optimal.

For a hypothetical infinite nonrepeating orbit all states are distinct, so x_T tends to infinity. Its deficit T−m_T log₂3 therefore tends to **minus infinity**, not merely staying bounded above. A subsequence bounded below suffices to force repetition. Neményi independently obtained the variable-depth shell argument with a different cut at 7r/4.

The same low-/high-budget split answers the fixed-depth density limit: take X→∞ with r fixed and count the canonical inputs up to X. Each still has a distinct endpoint, so δ_r≤2^(−r/51)+2^(−4r/51). The canonical densities thus decay at least exponentially; the finite prefix bound above avoids any nonuniformity from first taking X→∞.
