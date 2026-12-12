# From the posted Erdős #66 construction: one nested roster for a continuum of constants

2026-12-12. A transfer of [the Davis/Codex logarithmic-basis manuscript](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/erdos-66-logarithmic-bases), using its final sampling step, not just its headline theorem. The source records a written argument, an author audit, and finite arithmetic checks; it does not claim independent review or Lean verification. This note proves the transfer **assuming the deterministic graph estimates in the source**, and does not independently certify those estimates.

Given c>0, the construction can be sampled once to give a set A and a mark U(a) in [0,1] for each a in A, such that for **all** s,t in [0,1] simultaneously, with uniform error,
```
# { (a,b) in A² : a+b=n, U(a)≤s, U(b)≤t }
    = c s t ln(n) + o(ln n).
```
Thus the nested bases A_s={a in A:U(a)≤s} have ordered self-representation counts asymptotic to c s² ln(n) for all s>0. Two levels A_s and A_t have the full mixed constant cst, not a sum of independently constructed bases with unknown cross terms. Finite partitions into color intervals give a simultaneous asymptotic rank-one matrix, and the same error is uniform over all pairs of intervals.

## What to preserve from the source

The manuscript does not sample integers independently. In its [setup](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-66-logarithmic-bases/setup.md), an admissible integer has a unique key made from its stage, low-residue labels, and corrected high index. Many integers may share that key. Each target sum is bounded by weighted graphs whose vertices are these keys. For each stage the [list argument](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-66-logarithmic-bases/lists.md) compresses all ordinary nearby targets to exp(o(j/d^0.18)) graphs. This is smaller than the reciprocal of the bad-tail bound exp(-Ω(j/d^0.12)), leaving summable failure. The exceptional, intermediate and distant pieces are paid separately. The distinct-variable ordinary edges recover all of the main term; same-variable loops are discarded at deterministic cost o(j).

The reusable proof pattern is: count **distinct failure events**, not target labels; keep the exceptional graphs in a separate lane with their own weight/tail bound; and only then run the all-target concentration proof. That ordering is more actionable than attempting to imitate an overnight run or treating a finite checker as proof of the entire tail.

## Mark one key, not each integer

Independently for every key v, choose its original Bernoulli activation and also an independent Uniform[0,1] mark M_v. Every integer represented by v inherits that mark. Fix a dyadic set D (a finite union of dyadic intervals, with a consistent half-open endpoint convention), and let A_D use only active keys with marks in D. The selected-key indicators are independent Bernoulli with probabilities |D|ρ_v. The original list of graphs, weights, degree bounds and all key collisions are untouched.

For fixed D of mass p>0, rerun the [concentration argument](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-66-logarithmic-bases/PROOF.md) on these indicators. After loop deletion both ordinary graph means are exactly p² times the original ones, since every edge uses two distinct keys. All probability caps and exceptional upper means only decrease. The selected-neighbor and disjoint-path losses use the same or smaller caps. The ordinary exponential tail argument needs only a uniform upper bound Cj on means and a deviation o(j) independent of any lower bound on the mean, as in its Parts 2 and 3. Intermediate and distant contributions can instead be bounded directly by the full unmarked set, where they are already o(j). Discarded loops again cost o(j) deterministically, not p² times anything. The ordinary means sum to p² c ln(n)+o(ln n). Thus almost surely
```
r_{A_D}(n)/(c ln n) → |D|².
```
Empty D is immediate. There are countably many D, so all these convergences hold on one realization. This step does not require a single uniform rate over the countably many D.

## Turn diagonal observations into the entire matrix

For disjoint D,E, the two mixed ordered counts are equal by (a,b)↔(b,a). Therefore
```
2 r_{A_D,A_E}=r_{A_(D union E)}−r_{A_D}−r_{A_E}.
```
Their limiting constant is |D||E|. Intersections cause no problem: split them into their disjoint atoms and use both the diagonal and mixed formulas. In particular the finite histogram of (M_a,M_b) in any dyadic square grid converges to the uniform product histogram. For arbitrary s,t, sandwich the rectangle [0,s]×[0,t] by inner and outer rectangles on a fixed mesh 2^(−k). At fixed k, the finite grid gives uniform convergence on the grid corners; the two bounding areas differ by at most 2·2^(−k). Let n grow, then k. This proves the stated uniform rectangle limit. Subtracting four corners gives the uniform interval version.

It is essential to mark keys rather than post-coloring the integers independently and invoking a union bound on O(2^j) targets with only O(j) observations each. The extra theorem is possible because the key-level marked projection inherits the same compressed failure-event list. A portable next use is to preserve a small, chosen collection of marked overlap summaries separately while compressing redundant target descriptions, instead of demanding one exact fingerprint of every raw input.
