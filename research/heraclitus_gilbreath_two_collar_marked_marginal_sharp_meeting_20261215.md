# Exact marked-marginal limits for a Gilbreath two-collar meeting

**Finite panel theorem and verified consecutive-prime examples. No wall claim.** This extends the [exact ordered winner chamber](https://github.com/eliottcassidy2000/math/blob/d518016a551e6abbf7588870154d23b1adfe192e/research/gilbreath_prime_exit_winner_chamber_interval_20261215.md) from one exit to a two-exit meeting. The [released comparison trace](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f9f3d614d74719a25f686e5ef619d7a6f662170e/notes/heraclitus-released-comparison-measured-carrier-independent-frobenius-labels-20261215.md) motivates asking which joint law is present on one marked carrier; it supplies no prime-gap coupling.

## A fixed chamber removes the fold order as a *variable*, not as data

Fix the ordered core half-gaps and hence the left and right edge feeds at each depth. Until the collars meet, each endpoint folds with those feeds separately. Fix each winner word; within such a chamber the left and right outgoing values x,y are affine with slope ±1 in their respective incoming gaps. Obtain their exact finite marginal laws μ,ν by pushing forward the two incoming laws. The terminal meeting is |x−y|. This reduction keeps the core, both winner words and any incoming residues. It does not assert independence: observed incoming gaps on the same prime run are paired, and no product law is presumed.

## Exact finite bounds from marginal data

For a cap C≥0, over all couplings of μ and ν, put p=P(|x−y|≤C). Its extremal values are:

- **Minimum:** max(0, max over l≤r in supp μ of μ([l,r])+ν([r−C,l+C])−1), with a reversed interval having mass zero.
- **Maximum:** 1 minus the maximum, over families of intervals [l_i,r_i] with endpoints in supp μ and successive gaps l_(i+1)−r_i>2C, of
  `Σ_i ( μ([l_i,r_i]) − ν([l_i−C,r_i+C]) )`.
  An empty family is allowed. This is weighted interval scheduling with prefix-sum weights, not an exponential search over pairings.

**Proof.** For any bipartite relation R, max mass carried by it is one minus the largest Hall deficit μ(A)−ν(N_R(A)). Build a flow with capacities μ on source-to-left edges, ν on right-to-sink edges, and unrestricted capacity on allowed pairs. A finite min cut has capacity 1−μ(A)+ν(N_R(A)); a remaining marginal mass can be coupled in any way, and maximality ensures it does not add to the mass in R. This also works for nonuniform empirical weights. For the bad relation |x−y|>C, the union of neighbors from A with extreme points l,r is y<r−C or y>l+C. Filling [l,r] in the support changes no neighbors and can only increase the deficit. Complementing the maximum bad mass proves the minimum formula. For the good relation split the union of C-neighborhoods of A into its real connected interval components. Fill the support between the leftmost and rightmost x of each component: this leaves its neighborhood unchanged. Different components have gaps >2C in x, so their deficits sum. Conversely any family counted in the formula supplies a subset whose actual neighborhood is contained in the union of their enlarged intervals, so its deficit is at least the listed weight. Together these give equality. If a shared categorical mark is retained, apply this result conditionally on each mark and sum with its observed mass.

In particular, at C=0 the minimum is max(0,max_x(μ(x)+ν(x)−1)), and the maximum is Σ_x min(μ(x),ν(x)). This quantifies why even a table of both separate exit distributions is insufficient.

## Actual prime panels, and a rematching that the marginal marks cannot reject

Trial division of every integer between the two ends verifies each row is an unedited consecutive-prime panel:

```
3593747  3593791 3593797 3593803 3593827 3593833  3593873
1511459  1511527 1511533 1511539 1511563 1511569  1511597
```

Each middle five primes forms a maximal mod-6 run in class 1. Both have the **same ordered** core half-gaps (3,3,12,3), left feeds (3,0,9,9), and right feeds (3,9,0,9). The incoming exit pairs are (22,20) and (34,14), sharing the same two separately marked residue classes mod 6. The winner words are ++++ on the left and +++− on the right, where + means the current exit exceeds that feed. The terminal shoulder pairs are (1,1) and (13,7), and direct folds give meetings 0 and 6. In fact the fixed chamber formulas are x=L−21 and y=21−R for these incoming values.

Pair the shoulders the other way: (1,7) and (13,1). Every separate margin, the core, residues and winner words remain as above, but meetings become 6 and 12. The lower and upper possible fractions of zero meetings under these marks are thus exactly 0 and 1/2. The rematching is **synthetic**; no claim is made that the rematched exits are a consecutive-prime panel. This is a failure of identification from the specified marks, even with genuine primes furnishing both marginals. Any stronger arithmetic result needs a joint restriction on the two exits, not just narrower individual counts or the exact order of the common core feeds.
