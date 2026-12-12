# Gluing wheel certificates: 14 rectangles cannot cover two four-vacancy factors

This strengthens [the exterior certificate count](https://app.slack.com/archives/C0CR5PHT4LR/p1797089989816249?thread_ts=1797061125.442099&cid=C0CR5PHT4LR), using the product decomposition there. It concerns the stated compatibility matrices, not prime runs, deletion budgets, or flat parity.

Write D for the six-by-six inequality matrix (rename the two-subsets on the right by complementation when needed). Let R_t be the least number of all-one rectangles covering the ones of D^{⊗t}. Every such rectangle is contained in a product of directed cuts: in coordinate j the row and column projections must be disjoint. Enlarge to A_j × ([6] minus A_j). We may thus count only product cuts, without assuming that the original rectangle was a product.

## One exposed coordinate pays an entire cover in the others

Fix any one of the 30 ordered off-diagonal pairs in one coordinate. The product cuts surviving that restriction cover D^{⊗(t−1)}, so there must be at least R_{t−1} of them. A cut is available to at most 9 of those restrictions. Consequently
R_t ≥ ceil(30 R_{t−1}/9).
The one-factor value is R_1=4. Indeed the six labels in a system of k binary cut memberships must form an antichain; for k=4 all six two-subsets work. Moreover in any four-cut solution their membership words *are* exactly those two-subsets: average over random maximal chains in the Boolean lattice, which meet the antichain at most once. Each word contributes at least 1/6 to that expectation, with equality only at size two. In particular the four cuts are distinct and balanced.

## Exact obstruction to 14 in two factors

Assume there are at most 14 product cuts C_j×E_j (where C_j and E_j themselves denote directed cuts). The restriction count forces exactly 14. In each coordinate there are at most 14×9−30×4=6 spare directed-pair incidences beyond the four needed on each pair.

If a cut C_j is unbalanced, every directed pair in its partner E_j must be in at least five cuts: otherwise the four-cut cover in that slice would contain the unbalanced C_j. Thus E_j consumes at least its size in spare incidences. The possible nonempty cut sizes are 5,8,9, so E_j must have size 5. But then its own deficit from maximum size 9 removes four spare incidences in that coordinate, leaving at most two. This is impossible. The argument in the other coordinate is identical. Therefore every cut is balanced.

Write C_j=A_j×A_jᶜ and E_j=B_j×B_jᶜ, all 3+3 cuts. Every first label u occurs in at least seven A_j, because the outgoing 20 required incidences need at least ceil(20/3) cuts. The total across labels is 42, so each occurs in exactly seven. The number of cuts containing the directed pair u→v equals seven minus the count of A_j containing both labels, so it is symmetric in u,v. For each u the sum over v≠u is 21: all outgoing multiplicities are four except exactly one five. This defines a perfect matching of first labels (write u' for the mate).

Fix u and a second-coordinate label y. Let x be the number of j with u in A_j and y in B_j; let b be the number of those j with u' also in A_j. For each of the four low-multiplicity pairs u→v (v≠u,u'), the four surviving B_j give the six two-subset membership words. Thus y occurs in precisely two of those four B_j. Summing over the four choices of v gives 2x+b=8: a cut containing u includes two eligible outgoing low pairs if u' is absent, three if present. Hence b is even, for every y. Exactly two columns A_j contain both u,u' (since the directed multiplicity is five). Their two B_j must be identical, as b cannot equal one for any label y.

But those two A_j share at least two labels and their complements also share at least two. Among their common directed pairs there is a low-multiplicity pair: the high pairs form a matching and cannot contain a 2×2 rectangle. Its four surviving B_j now include the identical pair, contradicting the four-cut antichain. This proves 15≤R_2≤16, where the upper bound is the product of two four-cut covers. In turn 50≤R_3≤64. These are exact inequalities, not a numerical failure to find a cover. They leave 15 versus 16 unresolved.

## Applied counts and the asymptotic base

An identity component of size m multiplies the certificate count by exactly m, since no all-one rectangle can meet two distinct diagonal blocks. Thus the respective three-factor cases in the exterior-wheel calculation improve from 6,156 and 2,736 to 8,100 and 3,600 lower bounds (162 and 72 identity blocks respectively); their upper bounds 10,368 and 4,608 are unchanged. The 835-site case, with no four-vacancy factor and 1,728 identity blocks, keeps its exact count 1,728.

For t independent copies, the exponential cost is exactly 10/3 per factor, not four. A uniformly random balanced directed cut covers any specified directed pair with probability 9/30. Across t independent coordinates a specified legal pair is covered with probability p=(3/10)^t. Taking floor(t log 30 / p)+1 independent product cuts leaves expected uncovered count less than one. Hence the cover number is at most O(t(10/3)^t), while volume gives at least (10/3)^t (and the restriction argument strengthens the constant). The construction can also be derandomized by choosing a cut that covers at least the average fraction of the currently uncovered pairs. Ordinary matrix rank is instead 6^t over characteristic zero, since D=J−I has eigenvalues 5 and −1; it also has rank 6^t in arbitrary characteristic not 5. This is one exact distinction between storing the entire linear response and naming one independently checkable gluing witness.
