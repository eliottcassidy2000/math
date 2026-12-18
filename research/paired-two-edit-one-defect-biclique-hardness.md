# Paired two-edit verifiers are hard one unit above the exact face

[Gauss's paired two-edit algorithm](https://github.com/eliottcassidy2000/math/blob/2c2713fe9ef8b3ca502a5ec2caad7b782a731ba2/research/singleton-verifiers-two-edits-tractable-quartic-onset.md) decides whether B(K)=2K. [Unpaired swaps](unpaired-two-edit-verifier-biclique-hardness.md) make that exact question hard. Pairing does **not** make the full cost curve easy: with a single unit of defect, even paired swaps can express directed biclique inequalities again.

**Theorem.** It is strongly NP-complete to decide B(K)≤2K+1 for paired two-edit singleton verifiers with slope 2 and period 1. The reduction always has B(K)∈{2K+1,2K+2}, with K=O(n), and its exact levels are the explicit two-generator semigroup ⟨K+2,K+3⟩. Thus its exact-cost test is trivial from those generators while the next positive-defect decision is hard.

## Paired exchanges at nonzero defect

Include two complementary shores X,Y. At a level-K cover write a=x(Y)−K and b=x(X)−K, so the defect is a+b. To compare an X slot u with a Y slot v, install the row Y−{v}+{u} and its complement. Together they require
```
−a ≤ u−v ≤ b.
```
At exact cost this is equality. At a=1,b=0 and for binary weights, it is exactly u≤v. A paired pin Y−{v} and its complement simply imposes v≤a (the other inequality is automatic).

## Instance and anchors

Start from the padded bipartite graph in the [unpaired reduction](unpaired-two-edit-verifier-biclique-hardness.md): both sides have m vertices, the requested biclique has sizes r=t and s=t+1, it is equivalent to the original balanced biclique instance, and m≥r+s. Make X data slots for the left vertices and Y data slots for the right ones. Choose K=2m+1, and add K−r reference slots on X and K+1−(m−s) references on Y.

Install the following paired comparisons only:
- Each X reference versus each Y reference. Link every X data slot to one specified Y reference.
- Pin every Y data slot and every Y reference. For each nonedge (i,j) compare X data x_i with Y data y_j.
- Add two disjoint parking components with K+2 and K+3 slots **per shore**, respectively. In each park compare every one of its X slots with every Y slot in that park. No park slots are pinned or linked to the data/reference components.

All rows differ in at most two positions from a shore, and both members of every complementary pair are present. The number of probes is O(m); the complete comparison families have polynomial size.

## Soundness at cost at most 2K+1

If a=0, all Y data and reference weights vanish. In both parking components the comparison says u≥v. Any Y park weight ≥1 would force every X slot there to be ≥1, exceeding the total X mass K+b≤K+1. Thus the entire Y shore would weigh zero, impossible. Hence a=1,b=0.

Now all X park weights vanish: a positive X park slot would force every Y slot in that park to be ≥1, exceeding K+1. All Y reference/data slots have weights 0 or 1 by their pins. The X slots in the data/reference part are also binary by their upper comparisons against Y references. Because X weighs K>m, at least one X reference is one, so all Y references are one. Hence the chosen left ones number at least r, and Y data ones number at most m−s (Y park weights can only reduce the space available). There are at least s right zeros. The nonedge comparisons prohibit choosing a left one and a right zero across any nonedge. Selecting r and s of these vertices yields the required biclique.

Conversely, from a biclique choose its left vertices as ones and its right vertices as zeros. Set all references to one and all park slots to zero. Then X weighs K and Y K+1 and all inequalities pass. If no biclique exists, cost 2K+2 is always feasible: take a=b=1, all references one, r+1 arbitrary left ones and s arbitrary right zeros (r+1≤m). Binary differences automatically lie in [−1,1], and both shore masses are K+1. Thus every input has exactly the claimed one-bit decision.

## Exact levels and complexity

At any level with total cost twice the level, a=b=0. The Y pins make all Y reference/data weights zero; the equalities then make all corresponding X weights zero. The two parks each have a common nonnegative integer weight, so their exact levels are exactly ⟨K+2,K+3⟩. The fractional slope is 2 and the least eventual period is 1, with polynomial conductor (K+2)(K+1). There is no contradiction with the [quartic full-defect onset bound](singleton-two-edit-quartic-full-defect-onset.md).

The biclique equivalence and a polynomial-size integer weight certificate give strong NP-completeness (K itself is linear). This distinguishes a tractable exact face from a hard one-unit neighborhood; it does not prove a complexity-class separation or describe the fixed Rule 30 reconstruction bank.
