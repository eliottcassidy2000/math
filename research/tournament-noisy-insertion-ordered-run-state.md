# Noisy insertion in a tournament shuffle: the ordered state has at most 2s+1 runs

In the [cyclic-deck shuffle fiber](https://github.com/eliottcassidy2000/math/commit/d1060649fc18cde951d480c5a8f62e1e398fdda3), suppose one chain consists of a single newcomer and the other is a fixed ordered chain. Recovering the quotient arrows is exactly finding one of N insertion ranks; each allowed query is a threshold comparison. The [balanced shuffle formula](https://github.com/eliottcassidy2000/math/commit/09a8528fadd4bde007f727341559dfc9695433fa) does not apply. This is the comparison-only ordered-search model studied by [Rivest, Meyer, Kleitman, Winklmann and Spencer](https://people.csail.mit.edu/rivest/pubs/RMSKW80.pdf); the result here is an exact state representation for this tournament fiber, not a new asymptotic search claim.

## Exact run compression for any fixed lie budget

After any transcript, attach to each insertion rank its number of disagreements with the recorded threshold answers. Remove ranks with cost greater than s. **In the remaining order, the cost word consists of at most 2s+1 constant runs.** This bound is attained.

Choose any surviving rank x with cost k≤s. Walk left from x towards the first surviving rank, and right from x towards the last. A comparison answered truthfully at x contributes a unit increase if its threshold is crossed going away from x. A comparison answered falsely at x can contribute a decrease on just one of the two walks. The sum of the sizes of all decreases is at most k. The sum of the two net increases is at most 2(s−k), since both endpoints survive. Thus total variation on the two walks together is at most 2(s−k)+2k=2s, even before deleting any infeasible holes between the endpoints. Deleting holes cannot increase variation. A nonzero change of level costs at least one, giving the run bound. For sharpness take 2s+1 ranks, query every adjacent cut once, and answer truthfully at the middle rank; the costs are s,s−1,…,1,0,1,…,s.

Keep the run lengths and cost labels. Any cut between consecutive surviving ranks can be queried, even if infeasible ranks lay between them in the original chain. A reply increments the costs on the contradicted side, after which delete values above s and merge adjacent equal runs. The usual minimax recursion on this ordered word is exact; in particular at fixed s the state count is polynomial in N, at most a constant depending on s times (N+1)^(2s+1), per remaining query depth. A simple majority-binary-search strategy supplies a finite depth bound. An e-erasure budget adds exactly e to the nontrivial problem: ignore erased replies for the upper bound, and the adversary can spend every erasure up front for the lower bound.

## One lie: three banks, but their order matters

If at least one rank has cost zero, the state has the form (L,A,R), where A is the untouched interval and L,R are the numbers of already-spent candidates to its left and right. This also follows directly by intersecting the threshold constraints and allowing one violated bound. If no rank has zero cost, ordinary binary search on the surviving ranks is exact.

A cut splitting A after t ranks gives states (L,t,A−t) and (t,A−t,R). A cut taking h ranks from the far left spent bank gives one fully spent branch of size A+h and the other state (L−h,A,R); use reflection for the far right. Among exterior cuts with at most q total reads remaining, take the largest allowed h≤min(L,2^(q−1)−A) if testing that side: increasing h still leaves the all-spent side within its capacity and can only help the other side. Every test can first reject the candidate count weighted as (q+1)A+L+R>2^q, by counting distinct reply sequences.

Order is essential. The states (0,1,4) and (2,1,2) each have one untouched and four spent ranks. Three queries suffice for the first, by splitting off three of the outer spent ranks. They do not suffice for the second. Its total weight is eight, so the first query would need two branches of weight four, but every allowable threshold produces an unequal split. Both states are reachable: answer consistently on one end cut, or answer consistently on the two cuts surrounding the middle rank, respectively.

The [exact replay](../04-computation/tournament_noisy_insertion_ordered_runs.js) gives the largest N recoverable with q comparison replies and one lie:
```
q : 0 1 2 3 4 5 6  7  8  9 10  11  12
N : 1 1 1 2 2 4 7 12 22 40 76 142 268
```
It independently checks the compressed recursion against literal candidate mismatch vectors for small cases. For example a newcomer among 267 fixed vertices takes exactly twelve adaptive reads for one lie, rather than the 801 fixed reads from the single-coordinate-neighbor argument in the [balanced-gap note](https://github.com/eliottcassidy2000/math/commit/09a8528fadd4bde007f727341559dfc9695433fa).

The research transfer is to keep order, not just the histogram: [marked phase rectangles](https://github.com/eliottcassidy2000/math/commit/2402fabd5c222df036a48c1f3eea0f89a5d6cce7) distinguish equally colored but inequivalent boundary patterns, and [punctured Gilbreath controls](https://github.com/eliottcassidy2000/math/commit/209cc86c8e724119d1d63720e50cad367fbb0c2f) use location-sensitive state compression. Neither analogy is an assertion about actual prime behavior.
