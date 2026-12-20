# Exact finite binary cost of retaining the A4 Euler likelihood

[Hardy's finite frontier](https://github.com/eliottcassidy2000/math/blob/98004e04385028ac40f090326aaacbe39eb90297/research/hardy-a4-euler-full-count-exact-finite-budget-frontier.md) gives the exact cost for three-outcome reads, and the [binary scans of Gauss](https://github.com/eliottcassidy2000/math/blob/32c3813b2cf130741c26986a5b1e07bd2e636ce2/research/gauss-a4-euler-characteristic-adaptive-sufficient-read.md) and [Cauchy](https://github.com/eliottcassidy2000/math/blob/5a06c1f374f113ec16f47af67889e80390c8d477/research/cauchy-gilbreath-a4-euler-adaptive-likelihood-read.md) give the asymptotic optimum under local yes/no questions. At known nonorientability the exact finite binary price of preserving the whole score, or equivalently 100% of its squared-score information under the product reference, is
```
(3/2)(1−3^(−F)) + F·3^(−F).
```
The additive term is unavoidable, even when the algorithm can switch its binary predicate, revisit faces and use shared independent randomization. The mean is the same if charged under any input in the nonorientable family, provided the procedure is exact for the full family. This is the full-retention endpoint, not the entire finite partial-information frontier for binary queries.

## Why fresh faces and rereads must be paid separately

The three face symbols are 4,0,1 with raw probabilities 1/12,1/4,2/3. Their scores are 3,−1,0 and the Euler statistic is proportional to their product. Let N be the number of distinct faces queried. Before finding a true 1, an exact protocol cannot stop with an untouched face: hold the other unqueried faces at nonzero scores and vary that untouched face to change the product. Expose full symbols to the analyst in order of first inspection, even when the protocol sees just bits. The first k exposed symbols are independent under any input for k<F, by the proper-marginal law (adaptively chosen next names use only already inspected faces). On an all-nonzero prefix, inspection must continue. Thus E[N]≥Σ_(k=0)^(F−1)3^(−k).

For the additional queries, fix a face i and fix all F−1 other true symbols at nonzero scores. Freeze the independent random seed as well. Questions to the other faces then return fixed answers, so their intervening queries can be contracted from the decision tree for the unknown symbol at i. Since the other scores have a nonzero product, its three possible values must have different terminal answers. The resulting binary tree uses at least one query for every symbol, and at least two except possibly on one depth-one symbol. The maximal probability of a single symbol is precisely 2/3, so the conditional expected excess over one query at i is at least 1/3. The same conditional maximum holds for the nonorientable laws: relative to the product law their density is 1+constant·product of scores, so the conditional law remains normalized, preserves the mass 2/3 at 1, and puts total mass 1/3 on the other two. Exactness on the full family includes parameters with full support and therefore rules out ignoring a symbol even if a boundary parameter assigns it zero mass on a particular frozen tape.

All F−1 other faces have nonzero scores with probability 3^(−(F−1)), again by the proper-marginal law. Summing over i yields E[physical queries − N]≥F·3^(−F). Add the two bounds.

## Attainment and structure of equality

First ask whether each fresh face has count 1; stop at the first yes. If all answers are no, distinguish 0 from 4 on every face and compute the product. The first pass attains equality in the distinct-face bound. Its refinement probability is exactly 3^(−F) even under the nonorientable family: on the all-nonzero event the Euler correction integrates to zero since the single-site score has mean zero. Each refinement branch uses F extra bits. This proves the claimed finite cost.

At the product reference an optimal exact policy must isolate the 1 symbol in the first question on any still-live history. Indeed its conditional tree when all the *other* faces are nonzero must put the unique most probable symbol at depth one, and every such history can be completed with other faces nonzero. It cannot reread before all faces are inspected on a live branch: making any untouched other face a 1 would create an excess query outside the event charged in the lower bound. Thus up to ordering, swapping the yes/no labels and free randomization over those choices, the optimal structure is the stop-at-1 first pass followed by refinement.

## Product-score transfer

For independent sites, collapse symbols with equal score, suppose the zero score has probability q≥1/2, and let L_nonzero be the optimal single-symbol binary prefix-code mean conditional on nonzero. The same argument gives exact cost Σ_(k=0)^(F−1)(1−q)^k + F(1−q)^F L_nonzero. In the frozen-complement argument an optimal single-symbol prefix tree can put zero at depth one (the Huffman algorithm never has to merge a symbol of weight at least 1/2 until the last step). Conditional on nonzero the residual code then has mean L_nonzero. This generalization explains why zero detection and final resolution contribute separate costs.

These conclusions concern local binary face questions in the palette model, not pooled queries, mixed-characteristic descent, or prime adjacency.
