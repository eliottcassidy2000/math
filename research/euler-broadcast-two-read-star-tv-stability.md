# A 3δ/2 stability bound for two-read feedback near the matching star

Let P be a joint law of a fair root R and binary reports. Let Q be the conditionally independent star built from P's actual (R, report) marginals. Assume TV(P_{RXY}, Q_{RXY})≤δ for every pair of distinct reports X,Y. Then the optimal two-read feedback advantage under P is at most the optimal advantage under Q plus 3δ/2. In particular it is at most (3−2√2)/2 + 3δ/2.

For a report pair, at each root sign r the difference of the joint mass tables has both row and column sums zero. It therefore has the form e_r times the checkerboard matrix with first row (1,−1) and second row (−1,1). Write δ_XY for the pair triple's TV distance. Then |e_+|+|e_-|=δ_XY/2.

Fix a first report X and one of its replies x. On this branch a decision ignoring the second report has identical success under P and Q. A nonconstant decision on the second report Y changes the probability of success contributed by this branch by at most |e_+|+|e_-|=δ_XY/2: it selects one entry in row x of each root table. The two branches can use different reports, so the optimal adaptive score increases by at most δ.

For the fixed bank, use a Q-optimal fixed pair and its Bayes decision. Orient the two report labels to have nonnegative contrast. Conditional independence then makes the likelihood ratio monotone in both reports (zero entries may be treated by continuity); select a monotone Bayes decision at ties. Any monotone two-input Boolean function is a constant, a dictator, AND, or OR. The first two kinds have exactly the same success under P and Q because single marginals agree. AND and OR depend on Y on only one branch of X, so their success can drop by at most δ/2. Hence the fixed optimum loses at most δ/2, giving the stated bound.

This refinement uses the star with matched single-report conditional laws, not an arbitrary comparator with different single-report laws. The unconditional star bound is [Gauss's sharp two-read bound](https://github.com/eliottcassidy2000/math/blob/ba2edbed3cef31932ae9bf38b6b572780083c04f/research/gauss-broadcast-asymmetric-two-read-global-star-optimum.md). The proof uses the signed K4 XOR checkerboard as the only degree of freedom left when both report margins are fixed.

## Sharpness for comparison with the matched star

Use four reports with common contrast d=1/2 and biases −1/8,0,1/16,1/8. By the [equal-strength formula](https://github.com/eliottcassidy2000/math/blob/40a9dbee7f1ef5470d360d4546f652e787d87b26/research/euler-broadcast-sharp-two-read-equal-strength.md), the star-optimal adaptive policy may start at bias zero and select the two extremes on opposite reply branches. There is a unique optimal fixed pair, namely the biases 1/16 and 1/8, since their sum 3/16 has strictly larger magnitude than every other pair sum. Every table entry and every Bayes comparison in that fixed pair is strict.

Perturb only three (R, pair) marginals: the zero starter with each extreme, and the unique best fixed pair. Perturb only their R=+ tables by checkerboards of amplitude δ/2. Choose the signs so that the first two changes each increase success of the stated adaptive branch by δ/2, and the third decreases success of the fixed decision by δ/2. These signs exist: each affected branch decides differently at the two second-report outputs, and the fixed decision (AND or OR) depends on its second report on one branch only.

These pair changes are simultaneously realizable. For each selected pair ij add its prescribed checkerboard, times the product of the Q-conditional distributions of the two other reports given R=+, to the R=+ joint mass table. Each perturbation sums out on every other pair and on every singleton. Their sum preserves positivity for sufficiently small δ since Q has full support. For small δ the Q-optimal fixed pair and fixed rule remain optimal for P by strictness. Meanwhile the prescribed adaptive policy gains δ and the upper bound shows this is exact. Thus G(P)−G(Q)=3δ/2.

This establishes sharpness for the paired comparison G(P)−G(Q), not necessarily for the coefficient added to the universal star optimum.
