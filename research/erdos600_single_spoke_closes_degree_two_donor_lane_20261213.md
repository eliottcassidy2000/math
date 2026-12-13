# Erdős #600: the single-spoke move breaks every neutral two-contact bundle

Start with [Weil’s exact two-link paid graft](https://github.com/eliottcassidy2000/math/blob/6106a32c832299bf3708eb19d177033bf10524ef/research/erdos600-two-link-paid-graft-hall-expansion.md), [Euler’s suppressed donor multigraph](https://github.com/eliottcassidy2000/each-problem/commit/57d06cbea64d0a0111cad8d6bc639a3292ff390e), and the [missed-interaction card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md). The neutral one-to-three donor bundles arise only if a donor is required to move as a pair. A single endpoint can instead use its old contact as its new page. This also gives a direct **linear** bound with no structural decomposition of the recipient side.

**Theorem.** Let G be cap-one extremal at order n and g=F₂(n)−F₁(n). At any ordered adjacent pair (x,w), let b be the number of donor pairs in the link of w (excluding the central triangle) that meet at most two recipient pairs in the link of x. There is no upper bound on recipient degrees, or on contacts of the other donors. Then
`b ≤ (35/4)(g+3)`, equivalently `g ≥ (4/35)b−3`.
In particular, on any bounded-gap subsequence, only boundedly many donors of contact degree at most two can occur at **any** ordered edge. This closes the unbounded-degree-two donor lane, not the unrestricted adjacent-ratio conjecture.

## Single-spoke repair after removing the central page

Let x,w,v be the unique central triangle. Excluding it leaves disjoint recipient and donor links A and B, each a matching of vertex pairs. Any cross panel between one A-pair and one B-pair is a matching on their endpoints, since a double contact at one endpoint would give the other pair's old edge a second page. In particular an endpoint of a two-contact donor has at most two cross edges into A.

Select a set of positive-contact donors of contact degree ≤2 whose sets of recipient pairs are pairwise disjoint. Erase just the three central edges xw,xv,wv. From each selected donor choose one endpoint y with at least one cross contact and add the single spoke xy. The new spoke has one or two pages, exactly its old cross contacts into A. There are no edges between selected donor endpoints, since the donor link is a matching and only one endpoint of any pair was selected. Every old x-spoke has at most one new page, by disjointness of the recipient contact sets and the panel matching property. Every other old edge retains its old page and can receive at most one new page through x. Thus m selected donors give gain m−3 at cap two. In particular, one donor per isolated recipient bundle can move this way, even if no whole donor pair in that bundle can be grafted profitably.

## Combine a maximal packing with two paid moves

Put G₀=g+3. Choose a maximal disjoint family as above among the positive-contact low-degree donors, and let D be the union of its recipient sets. The single-spoke move gives m≤G₀, and consequently |D|≤2G₀. By maximality, every positive-contact low-degree donor meets D. Write I for the number of low-degree donors with **no** contacts outside D, including those with no contacts at all, and X for the set of recipients outside D touched by the others. Every such other donor has exactly one outside recipient.

Now pay D (erase the rooted recipient triangles, as well as the central one). Move both endpoints of every donor counted by I and of one donor per distinct recipient in X. Those outside residual contacts form a matching on pair-nodes. This is precisely a legal paid graft, with gain 2(I+|X|)−3|D|−3. Therefore
`|X| ≤ I+|X| ≤ (G₀+3|D|)/2`.

In a separate repair pay D∪X and move **all b** low-contact donors. There are now no outside pair contacts for these donors, and the gain is 2b−3(|D|+|X|)−3. Thus
`2b ≤ G₀+3(|D|+|X|) ≤ (5/2)G₀+(15/2)|D| ≤ (35/2)G₀`.
All three repairs take place at exactly the same vertex count. This argument uses the endpoint chart in the first move and the pair chart in the other two; neither chart alone gives the stated bound.

## What has, and has not, moved

The bound does not require the entire donor shore to have degree two. It excludes arbitrarily many low-contact donors mixed into an otherwise dense or high-codegree panel. The next unresolved regime has almost all donors of contact degree at least three at every examined edge. In particular [Gauss’s cubic split-donor result](https://github.com/eliottcassidy2000/math/commit/48b09e6e3e23d8664cd9b3cee3e6d72256276bbd) and the high-contact endpoints are not subsumed by this theorem.

Three archive checks:
- [The small-modulus Lonely Runner cover](https://github.com/eliottcassidy2000/math/blob/d12080e157ce58a74a3521579ff6958fd99ec9d9/04-computation/lonely_runner_n14_frontier_s363.py) turns a failed local search into a necessary cover condition. Here maximal single-spoke packing produces the actual recipient hitting set D.
- [Signed Hamilton matrix control](https://github.com/eliottcassidy2000/math/blob/d12080e157ce58a74a3521579ff6958fd99ec9d9/04-computation/lrc14_chi7_hamilton_split_thm2523.py) retains the incidence compared by the sign form, not just the magnitude. Here the two pair-labels of a donor are insufficient until a supporting actual endpoint is chosen.
- [The dyadic score-collision chain](https://github.com/eliottcassidy2000/math/blob/d12080e157ce58a74a3521579ff6958fd99ec9d9/05-knowledge/results/lagrange_chanpak_score_collision_chains_and_dyadic_dial_reflection_20261211.md) keeps a small register that cannot be reconstructed from the compressed score alone. The single spoke is the missing option in the pair-only multigraph model.
