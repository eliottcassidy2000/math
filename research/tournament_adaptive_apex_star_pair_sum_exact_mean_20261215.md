# Exact average cost for growing a labeled tournament one apex at a time

The [five-label adaptive seed](https://github.com/eliottcassidy2000/math/blob/221f691393e591fd4a8600339b19f80659daf5d6/research/tournament_mod4_adaptive_one_exact_full_reconstruction_eight.md) takes at most eight seam reads with one exact upgrade. Here is an all-order extension with exact expected incremental cost and optimal stopping distribution within its one-apex probe class. It is not a lower bound for global strategies in which several unseen vertices appear in one seam.

Suppose the old tournament on k≥3 labels is already known and add v. Write x_i∈{0,1} for the new arc coordinate (the same chosen labeled edge-bit convention as the signless seam). Seam {v,a}|{b,c}, where a,b,c are distinct old labels, returns x_b+x_c plus the two known old edge bits. Subtract the known integer modulo 4; as x_b+x_c is 0,1,2 the resulting residue identifies the exact pair sum. Every pair of new arcs is available this way. No additional exact read is needed. Conversely every seam involving v is such a pair-sum read.

## Both worst-case and average are exact

After any adaptive history, sums 0 or 2 fix their two endpoints, and a sum of 1 says opposite. The unknowns break into connected bipartite components of those opposite constraints, each with one unfixed bit. Under the uniform labeled tournament these bits are independent fair coins conditional on the full transcript. Between two unfixed components a query closes both with probability 1/2 (a reply 0 or 2) and otherwise merges them into one. With one component left, query it against a known bit if available. Without known vertices the one component covers k≥3 indices, so two members of the same bipartition side exist; their pair sum fixes that last bit. For a fixed strategy the unrestricted worst case is exactly k reads **in this incremental class**: an adversary can always give 1 across two unanchored components, while all other queries can reduce their number by at most one. A fixed odd triangle with a spanning tree attached also uses k readings.

In the fair model, always comparing two unfixed components while possible minimizes the remaining query count stochastically, not just in mean. Couple the fair coins with any competing strategy: a step between two unresolved components lowers their count by one plus the fresh fair coin; any other step lowers it by at most one. On the final component the greedy step finishes, so it has the same hitting law as repeatedly subtracting 1+Bernoulli(1/2) until hitting a nonpositive count. This argument holds conditional on any old board. For t≥0 and T_k the exact optimum stopping count,
    
    Pr(T_k > t) = Pr(t + Bin(t,1/2) < k).
    
The abstract mean recurrence is E_0=0, E_1=1, E_c=1+(E_(c−1)+E_(c−2))/2 for c≥2. (Only attainable states of the k≥3 problem are used.) Its solution is
    
    E_k = 2k/3 + 2/9 − (2/9)(−1/2)^k.

Hence on n≥5 uniform labels the eight-read seed followed by this construction has expected total at most 8+sum_(k=5..n−1) E_k, or (2/3) binom(n,2)+(2/9)n+O(1), with at most one exact sum on every path. The full worst case of the displayed scheme is at most binom(n,2)−2; those claims are upper bounds for full tournament reconstruction, not optimum unrestricted budgets. The typical saving comes from answers that fix both components at once, not from a final precision upgrade.

[Replay](../04-computation/tournament_apex_pair_sum_mean_20261215.js) reconstructs all 65,528 binary words at incremental widths 3–15 and checks the whole distribution and mean at every width. This is a restricted pair-only case of [additive coin-weighing](https://arxiv.org/abs/1805.02977); unlike that model, there is no given total and the queried subsets here have exactly two coordinates after removing the known tournament terms.
