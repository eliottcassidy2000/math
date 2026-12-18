# Fixed-prior deadline compression has a different, linear minimax cost

The [geometric-menu theorem](https://github.com/eliottcassidy2000/math/blob/930dd3cede44c40da6051419696f621c20e67fa5/research/littlewood-gilbreath-deadline-log-grid-sharp-capacity.md) deletes candidate inputs and then optimizes the remaining prior. Here the original prior is not changed: a logger records only a block label for the actual hidden deadline. The suffix observation remains intact. The two tasks have different rates.

Let X be the original deadline, Y the suffix reading, and B the label of a deterministic partition of the original deadlines. By the chain rule,

    I(X;Y)−I(B;Y) = Σ_b Pr(B=b) I(X;Y | B=b).

Conditional on a block, the channel rows have not changed. The [exact nested capacity](https://github.com/eliottcassidy2000/math/blob/f48106ec5861f9bed4f9d021f913ac087872061c/research/gilbreath-deadline-channel-exact-capacity-and-jacobi-spectrum.md) applies just to the retained rows, since the fine suffix within an interval determined by those rows is independent of the selected row. Thus for any partition the exact worst-prior loss is the maximum capacity of one block. The upper bound is an average; equality is achieved by concentrating the prior on a block with maximum capacity and using its maximizing prior. The exact weighted bound also holds if block probabilities are specified ahead of time, and then is attained by choosing each conditional prior separately.

For a contiguous block i,…,j of available positive masses let t_i=log q_i. Its exact loss budget is

    c(i,j) = log(1 + Σ_(r=i+1)^j W(t_r−t_(r−1))),
    W(d) = (1−e^(−d)) exp(−d/(e^d−1)).

Define a nondecreasing prefix sum S_i=Σ_(r=2)^i W(t_r−t_(r−1)). In particular this is a one-dimensional bottleneck partition with block score S_j−S_i; it does not need a sampling experiment or a capacity search over priors. For a proposed budget h in exponentiated units, greedily take the longest block with S_j−S_i≤h, and repeat until all rows are labeled. This minimizes the number of labels: by induction its b-th ending index is at least the b-th ending index of any competing partition; a competing feasible block can have its start moved right without increasing its score. The finite exact budget is the smallest feasible member of the candidate set {S_j−S_i : i≤j}; each feasibility test takes O(m) comparisons by scanning. An edge across a label boundary is *not* in either block score.

## Dense limit and sharp distinction

In a log interval of width D, a block of log width d has worst-prior loss at most log(1+d/e), using W(u)≤u/e. The supremum reaches this value when every positive mass in the interval is available, as seen already from arbitrarily fine finite submenus *within* the block. With k contiguous labels on the full continuum, one log block has width at least D/k and cutting at equal log widths attains that bound. The exact minimax loss (supremum over priors, attained as a limit of finite priors) is therefore

    log(1+D/(e k)) = D/(e k) + O_D(k^−2).

The optimized replacement menu on the same interval has quadratic loss in k. It cannot guarantee a quadratic loss for this labeling task. Even a two-deadline block of log width d has loss log(1+W(d))=d/e+O(d²). Explicitly only the upper deadline may yield an observation in (q_lower,q_upper]; if its prior probability is p, that event has conditional probability r=1−e^(−d) and the mutual information is H_b(pr)−p H_b(r)=pr log(1/p)+O(r²) for fixed p in (0,1). Taking p=1/e gives the sharp first-order lower witness with just one exclusive suffix event.

This is a statement about information under arbitrary allowed priors of a nested suffix model. It distinguishes optimizing a synthetic capacity from faithfully recording a deadline drawn from a fixed law. It neither assumes nor bounds the actual law of prime gaps.
