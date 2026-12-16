# Exact randomized one-erasure edge-read budget on every cycle

**PROVED.** Keep the [shared-edge model](https://github.com/eliottcassidy2000/math/blob/47a0c89bcd37b4fbc80a7462d509cece4af995b4/research/shared-edge-erasure-round-gap-cycles-and-petersen.md): center all zero, each rival supported on the two actual edges incident to its vertex. At most one located erasure is fixed before the private coins. There are no false answers, no rereads, and every query submitted in a batch is charged. The required distinction is center versus any rival. Put n=|C_n|.

| Cycle | Two batches: exact worst-input expectation | Unrestricted feedback: exact worst-input expectation |
|---|---:|---:|
| n=2k, k≥2 | k+1 | k+1−1/(2k) |
| n=2k+1, k≥1 | k+1+2k/(2k+1) | k+1+(k+1)/(2k+1) |

In particular C₅ needs 19/5 in two batches but 18/5 with unrestricted feedback. Its deterministic worst cost is four in either case. This is a gap invisible to worst-case depth.

## Reduce minimax to uniformly erasing a named edge on the zero input

For any deterministic tree, declare rival on seeing a one, without making more queries after the charged current batch. For a given erased edge, a rival can only stop the tree earlier than the all-zero input. Random rotation of a deterministic policy therefore turns its average on uniform erased edges into a worst-input guarantee. The reverse inequality follows by averaging any randomized policy against the uniform erased-edge distribution and conditioning on its private coins. For the attaining policies below the no-erasure cost is d0, no larger than their uniform-erasure average. Thus the uniform-erasure calculation suffices for both bounds in this case.

Write d0=ceil(n/2). The all-live trajectory needs at least d0 queries. Any trajectory that actually encounters the erasure needs at least d0+1 queries. If the all-live trajectory already takes more than d0, the average is at least d0+1: erasures off that trajectory leave it unchanged. All formulas in the table below that threshold can therefore be obtained only on all-live trajectories which are minimum edge covers (the two-batch even value can tie the threshold).

## Unrestricted feedback

For an odd cycle, the deterministic boundary-pairing policy in the earlier note uses exactly d0 queries on its all-live branch and at most d0+1 after an erasure. Precisely d0 out of n named erase locations hit that branch. The resulting d0+d0/n is also the lower bound for any minimum all-live cover.

For an even cycle, a minimum all-live cover is one of the two alternating perfect matchings. Erasing its first queried edge lets the reader use the opposite matching, at total cost k+1. If any later matching edge is erased, the earlier live matching edge rules out the opposite perfect matching, so the number of live queries is at least k+1. This makes the total at least k+2. It is attainable by following the original matching except for the erased edge, then rescuing its two endpoints with their respective other edges. The surcharge averaged over all n edges is (1+2(k−1))/(2k).

## Two batches

A minimum all-live trajectory must buy its entire cover in the opening. Indeed, if the opening has p<d0 queries and p>0, it leaves at least n−2p uncovered vertices. The final batch, still vulnerable to one erasure, must query all their incident edges, at least n−2p+1 distinct edges. Its total is at least n−p+1>d0. For p=0 the fixed bank needs all n edges.

For even n, the opening is now a perfect matching, and every erased queried edge forces exactly two extra queries. For odd n, a minimum cover is one two-edge path and k−1 isolated selected edges. Erasing either edge of the two-edge path loses one endpoint and costs one extra query. Erasing an isolated edge loses both endpoints and costs two extras. Simplicity forbids rescuing both isolated endpoints with a single live query. The summed cost across the n possible erase locations is therefore n(k+1)+2+2(k−1), proving the table. Randomizing a cyclic rotation of the opening gives the stated worst-input expectations.

## Petersen: a matching-intersection diagnostic

Petersen is edge transitive in its Kneser presentation (two-element subsets of a five-element set, adjacent when disjoint). Use the same uniform-erasure argument on its 15 edges. An optimizing all-live trajectory has five queries: six or more would already give an average of at least six. In two batches all five must be in the opening. With fewer, an unresolved vertex needs all three incident edges in the second batch, and a total of five live edges would have to be a matching. As with an even cycle, erasing any one opening edge then costs two separate rescues. Thus the exact two-batch value is 5+10/15=17/3.

For unrestricted feedback, the optimal all-live ordering of a perfect matching has exactly the first two queries repairable with just one extra total query. The six perfect matchings consist of the all-spokes matching and five one-spoke matchings: three spokes is impossible because the two unused indices would have to be adjacent on both pentagons. Deleting the one spoke's index leaves a four-vertex path on each pentagon, fixing its matching. Any two of the six perfect matchings share exactly one edge (check the two relative distances of their spoke indices). If the first query is erased, switch to a matching avoiding it. If the second is erased, retain the first edge and use the unique other matching that contains it; this other matching avoids the second. If any later edge is erased, the two already-live matching edges force the original matching, which cannot be completed. Rescuing the erased endpoints separately is then optimal. The exact expected value is 5+(2+2·3)/15=83/15. In contrast, an even cycle has two disjoint matchings and only the first query has a one-extra-read repair.

These formulas use edge transitivity and local two-rival sharing, not the [one-global-core sunflower](https://github.com/eliottcassidy2000/math/blob/f7f99dc518617f9a7b2fe7c1325e97e780003cac/research/fermat-sunflower-one-erasure-exact-randomized-two-batch-core.md). It changes neither any literal Collatz product bank nor the availability of actual prime packets.
