# Two-prime holonomy: optimal partial observations are a min-cost flow

[Euler's highest-digit selector](https://app.slack.com/archives/C0CR5PHT4LR/p1796859974727499) solves complete recovery with two primes by bipartite matching. The [full ambiguity group](slack_seminar_square_sum_signed_holonomy_variable_moduli_20261209.md) supplies a strictly finer objective: which probes remove the most ambiguity when the budget is too small for full recovery? For two primes this also has an exact polynomial-time solution, even with unequal precision layers, old pins, and prescribed costs per branch.

## Partial queries cover a weighted forest

For each prime p, the components of the digit-j forest refine as j grows. Regard the components, with their digit tags, as nodes of a rooted refinement forest; consecutive identical sets at distinct digits are distinct nodes. Give an unpinned node weight \(\log p\), and a pinned node weight zero. A full reading at a branch v pins exactly the previously unpinned nodes along the chain containing v (possibly none). More precisely it can assign values on that chain, but on a nonempty solution set any actual response is consistent and removes exactly one independent base-p digit there. Therefore for a set of branch probes A:
\[
 \log\frac{|\text{ambiguity before}|}{|\text{ambiguity after}|}
   =\sum_{p}\ \sum_{\substack{\text{live digit nodes }U\\U\cap A\ne\varnothing}}\log p .
\]
The same formula holds with arbitrary nonnegative per-digit weights if importance, not just number of assignments, is the objective. Prior lower-depth pins simply turn the corresponding weights off. In particular a strategy that adaptively chooses which vertex to read based on the values seen cannot improve this information objective: for each realized set of vertices it has removed a fixed amount of ambiguity independent of those values.

## Two forests as a single flow network

Use disjoint copies of the forest for p and the forest for q. Add a source above the p-roots, direct those tree edges down, direct the q-tree edges up, and add a sink above the q-roots. A missing-prime case can use a single zero-weight root. Every branch vertex v gives one *crossing arc* from its p leaf to its q leaf, with capacity 1 and any specified reading cost. Several vertices having the same pair of leaf cells give parallel arcs. For a tree node U of weight \(w_U\), the unique arc entering it on the left (or exiting it on the right) is replaced by two parallel arcs:
- capacity 1 and cost \(-w_U\);
- capacity k (or unlimited) and cost 0.

Now send k units of minimum-cost integral flow. Every unit uses one crossing arc and hence chooses a branch, with no repeated branch. The usage of each tree node is the number of selected branches below that node. If nonzero, an optimum takes its first unit on the negative-cost arc, earning its reward exactly once. Thus flow cost is precisely the total specified branch cost minus the weighted amount of ambiguity removed. Conversely every k-element branch set supplies such a flow, so this is an exact selector, not a relaxation or a greedy bound. Acyclicity of the whole source-to-sink network and integral capacities allow ordinary min-cost flow; the construction also handles at most k by selecting the best value among flows of size 0 through k. For actual information weights, comparisons can be done by comparing the corresponding products of the two primes (equivalently exactly comparing sums of their logarithms).

For complete recovery, weights merely indicate whether the highest cells have been hit; this specializes to the earlier bipartite matching answer. For three primes the same path-through-two-forests construction does not carry the branch identity through the middle leaf. The known three-dimensional matching obstruction therefore survives for complete recovery, while the *two*-prime partial-recovery problem is still exactly tractable. This concerns the choice of coordinate branch probes, not a restriction to arbitrary CRT linear combinations of all branch values.
