# One wrong named contact report: balanced four-switch groups

The [pooled summary theorem](https://github.com/eliottcassidy2000/math/blob/b8ff1490352092d239963cedd2b7688f15a95512/research/split-witt-two-direction-pooled-summary-fibers.md) gives four independent groups of four hidden switch bits with quota two in the balanced sixteen-cube example. Suppose more generally there are G≥1 groups of that type. Each named physical-parent query reads only its group's particular bit. Repeating a component means using a different physical parent with the same bit. With one wrong report, the exact worst-case budget is
```
adaptive:  4G+2
fixed:     7G.
```
With e additional flagged erasures the adaptive budget is 4G+2+e, assuming enough fresh parents to retry an erased component query. At G=4, the one-lie budgets are **18 adaptive versus 28 fixed**, compared with 12 adaptive without errors. No promise about the actual Lie location is used.

## Adaptive upper bound

Read all four bits in each group. A lie, if present, flips a single bit, so it makes one group have count one or three. If every count is two, all replies are correct. Otherwise the one faulty group has exactly three possible true words, identified by which of its three majority replies was wrong. The lie has been spent. Recheck two of those bits, at different physical parents; the third candidate is determined by elimination. Flagged erasures can be retried at fresh parents.

## Adaptive lower bound

First answer consistently, ensuring the first two *distinct* switch coordinates queried in each group receive opposite answers. Up through three requests in a group, two possibilities survive. If two or fewer distinct bits have been read, there are at least two clean completions. If three distinct bits have been read, there is a clean completion and there are two alternatives obtained by changing the unread bit and one of the queried bits opposite to it, each costing one lie. Consequently a successful strategy must give all groups a fourth request on this provisional path.

Take the last group to receive its fourth request. At this point at least 4G requests have occurred, and a proposed 4G+1 strategy has at most one remaining. If this request reads a fourth distinct bit, answer with a lie: the resulting three-majority transcript has three legal candidates in that group alone, defeating any one binary question. If this request does not complete four distinct bits, answer truthfully instead. With at most two distinct bits there are two clean completions. With three distinct bits and one repeat, there is still one clean completion and at least one one-lie alternative: the single repeat can eliminate at most one of the two alternatives from the three distinct answers. In either case one additional binary reply cannot distinguish the candidates (their legal transcripts count at least three). This argument respects all other groups by holding their actual bits fixed to a completion of their truthful answers. For e erasures, the adversary can spend them on the first e requests, giving the additive lower bound.

## Fixed budgets, including other balanced or unbalanced quotas

For a group of h bits and a mixed quota 0<a<h, assign nonnegative multiplicities to the h component reads. Any two allowed words can differ by exactly a named swap; given any pair of positions such a swap occurs in the code. More generally they differ on a nonempty collection of swaps. Thus required distance D=2t+e+1 is equivalent to the two smallest multiplicities summing to at least D. The exact cost per group is
```
floor(D/2) + (h−1) ceil(D/2).
```
Choose the smallest multiplicity to be floor(D/2), and all others ceil(D/2). For the lower bound, if the smallest multiplicity is x≤floor(D/2), every other is at least D−x, and that total is minimized at the largest possible x; if x≥ceil(D/2) the resulting uniform lower bound is no better. Costs add across groups. With h=4 and one lie this gives 7G, regardless of which physical parent realizes a repeat. Unmixed groups cost zero. These budgets do not apply if general parity queries across components are allowed or if repeat component reads themselves are forbidden.
