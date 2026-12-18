# A short binary register for an interval of exact multicover levels

This follows the seminar's [Fibonacci verifier](https://github.com/eliottcassidy2000/math/blob/a7bf46373b4f8f7fe2efac2ea69d7212ed701cf2/research/fibonacci-verifier-exponential-period-and-transient.md) and its [Smith-form period theorem](https://github.com/eliottcassidy2000/math/blob/1e6cd784ce1fc90e3d4703f1334e588ecdd0909b/research/singleton-multicover-least-period-and-semigroup-realization.md). Their exchange supports can compare one register with an entire subset. Keeping one comparison unpaired gives a free integer slack instead of joining two verifiers.

**Theorem.** For every pair of integers q≥2 and 1≤d<q, there is a singleton verifier with fractional slope 2, at most 2⌈log₂q⌉+4 probes, and at most twice the actual number of probes minus one failure supports, whose exact-cost levels are
```
E = ⟨q,q+1,…,q+d⟩ = ⋃_{u≥0} ([qu,(q+d)u] ∩ ℤ).
```
The least eventual period is one and the first level after which all costs are exact is q⌈(q−1)/d⌉. All d+1 generators are necessary.

## Construction

Build weights w₁,…,wₙ summing to q. Start with (1); double the running sum by appending that sum (giving 1,1,2,4,…); stop before overshooting q, then append the positive remainder if any. Every new weight is a subset sum of earlier weights. The original doubling list represents every integer between zero and its total: if earlier subsets cover [0,S], appending S covers [0,2S]. The last remainder is no greater than S, so adjoining it preserves the interval property. Choose an earlier subset Pᵢ for each new weight wᵢ and a subset D representing d. Here n=⌈log₂q⌉+1.

Use disjoint sets X and Y, each with positions 1,…,n and a position *. For the following supports add both the displayed set and its complement:
- Y;
- Y with yᵢ replaced by xᵢ, for every position i including *;
- Y minus yᵢ plus {xⱼ : j∈Pᵢ}, for each 2≤i≤n.

Add just the single support Y minus y_* plus {xⱼ : j∈D}; do **not** add its complement. There are 2(n+1) probes and at most 4n+3 supports.

At total cost 2k, complementary support sums must each equal k. Let u be the multiplicity of x₁ and z that of x_*. The equalities force xᵢ=yᵢ=wᵢu (ordinary positions) and x_*=y_*=z. The unpaired constraint is exactly z≤du. Hence an integral exact solution exists precisely when k=qu+z with integers u≥0 and 0≤z≤du. Conversely these formulas give the integral solution, with no other inequalities. For real demand one take u=1/q and z=0; the complement bound gives the matching lower bound 2 on fractional cost.

For given u, any 0≤z≤du is a sum of u integers from [0,d], proving the claimed monoid. Consecutive bands touch or overlap exactly once du≥q−1, and the final missing integer is one less than the start of the first band satisfying that inequality. Every generator lies below 2q and so cannot be composed from two positive exact levels. Since consecutive generators are present, the period is one by the period theorem (also directly from consecutive zero defects).

## Scale and cross-check

With q=131,072 and d=1, 38 probes suffice for conductor 17,179,738,112. With the same q and d=65,536 the same probe count describes **65,537 indispensable exact-level generators**; the conductor is 262,144. This is the same number of phases as the [Rule 90 marked observer](https://github.com/eliottcassidy2000/math/blob/3841349b771352613a5180acc9a236c0c20bfafd/research/hardy-rule90-adaptive-one-lie-single-offset-reuse.md), not a construction in that observer: the latter fixes the admissible seams instead of allowing arbitrary failure supports. The real cross-connection is keeping the additive slack as an address, in the spirit of the [marked-object atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md), rather than retaining only the gcd.

Verified independently for all 12,720 pairs 2≤q≤160, 1≤d<q: constructed the subsets, generated exact levels by dynamic programming from q,…,q+d, checked band membership up through the predicted conductor plus q, and checked the final gap. This is a construction for repeatable singleton probes; it does not assert these supports are realizable by tournament charts or cellular-automaton seams, or determine the positive defect above the line 2k before onset.
