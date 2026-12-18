# The adaptive truthful frontier is sharp for every fixed error budget at even degree parity

Euler proved the [all-budget truthful lower bound](./dark-circle-arbitrary-budget-truthful-frontier.md): after the clean star, with r unresolved sign labels and t≥2 wrong extra reads allowed, put m=ceil((t+1)r/2). The lower bound is m+t, or m+t+1 if (t+1)r is even. The [regular first bank](./dark-circle-adaptive-fixed-many-errors-sharp-leading-constant.md) and [linear-overhead refinement](./dark-circle-adaptive-error-overhead-linear-in-budget.md) can be completed with **at most t+1 additional reads**, matching the stronger lower bound for every fixed t and all sufficiently large r of even degree parity. For odd degree parity the same construction leaves at most one read of uncertainty. This generalizes the previously exact +3 for t=2.

## Why there is at most one pair alternative

Take a girth-at-least-five first bank of degree d=t+1 whose cuts of size ≤2t isolate only a singleton or an adjacent pair. Choose a nearest feasible sign word as base; its mismatched edges are S with b=|S|≤t. A pair flip is possible only at b=t and then every suspect edge must cross that pair. If S contains two disjoint edges, a pair flip must consist of one endpoint from each. There is **at most one** edge between the two endpoint sets: two cross edges sharing an endpoint would make a triangle with one suspect edge, and two disjoint cross edges would make a quadrilateral with both. Thus at most one adjacent pair can be feasible.

Otherwise S is a star (pairwise intersecting edges could only fail to be a star by forming a triangle). A candidate pair must contain the center, since for t≥3 two vertices cannot cover all its leaves and for t=2 the two leaves are not adjacent. Its partner has to be on a nonsuspect incident edge. There is only one such edge at a regular center, giving at most one pair. In the odd-degree construction below a high-degree center cannot belong to a feasible pair.

## Remaining lies give a sharp finishing potential

The base has residual allowance t−b. For a feasible singleton v its residual allowance is
```
 ℓ_v = 2 deg_S(v)−b−1
```
in the regular case, and one less for the possible high-degree vertex. For any two singleton candidates their suspect degrees sum to at most b+1, since their only shared incident edge could be the pair between them. Thus **if a singleton has positive residual allowance, there can be no other singleton candidate**. Its allowance is at most b−1. If all singleton allowances are zero, there are at most three singleton candidates by the incidence bound deg_S(v)≥ceil((b+1)/2). When b=1 there are only two, and when b=2 at most one.

Use potential Σ_candidates(1+remaining allowance). At each step with several candidates left, select any two that disagree on a label. Compare that label against a fresh outside label on which all original candidates agree. Whichever answer comes back, at least one candidate either loses an allowance unit or is removed. No reread is needed: only a bounded number of labels can vary, and at large r there are enough outside references not used by the first bank. Stop when one candidate remains. The number of queries is bounded by the initial potential minus one, i.e. the sum of allowances plus the number of alternatives.

- If there is a positive-allowance singleton, the base and that singleton together have allowance at most t−1, and there are at most two alternatives including the possible pair. Cost ≤t+1.
- If all singleton allowances are zero and b<t, there is no pair. At most three singletons cost t−b+3≤t+1 when b≥2, and the b=0,1 cases satisfy the same bound directly.
- If all singleton allowances are zero and b=t, nobody has lies left and at most four alternatives exist (three singletons plus one pair). This is ≤t+1 for t≥3; at t=2 there is at most one singleton and one pair.

This finishes at m+t+1 in all cases.

## Existence and both degree parities

For dr even choose a large d-regular bank as in the [configuration proof](./dark-circle-adaptive-fixed-many-errors-sharp-leading-constant.md). At fixed d the standard [Wormald short-cycle law](https://www.sciencedirect.com/science/article/pii/S0095895681800226) gives positive probability of any fixed girth bound, and the cut union bound in that proof excludes all cuts ≤2t with both shores above a sufficiently large fixed K, with probability 1−o(1). Choose girth ≥K+1, so a smaller shore is a forest. This ensures the requisite singleton/adjacent-pair rule by |δS|≥(d−2)|S|+2 components on a forest.

If dr is odd, d is odd. Start with such a graph on r−1 vertices, choose (d−1)/2 edges whose endpoint sets are pairwise far apart (distance at least K+1), subdivide all of them through the one new vertex z, and add one edge from z to a further distant old vertex w. Here subdividing several edges through z means replacing each selected edge uv by uz and zv, using the same z. Old endpoints keep degree d; z has degree d; w has degree d+1. All choices exist by bounded degrees and large order. Every new cycle through z is either the replacement of an old long cycle using one selected edge, or joins two previously distant edge sets or the distant site w. Thus the girth bound holds. For a cut, its restriction to the old graph has no more crossing edges: each replaced edge contributes at least its original crossing indicator. A shore with fewer than K old vertices acquires at most one new vertex and is still a forest. The same small-cut rule follows, with no feasible pair involving w because its pair cut would have size at least 2t+1. The first bank has exactly ceil(dr/2) reads, and the same finish applies.

Combining with the truthful lower bound gives equality at even dr and at most a one-read gap at odd dr. This is the clean-star, no-reread model on actual sign comparisons; it does not cover corruptions in the anchor distances.
