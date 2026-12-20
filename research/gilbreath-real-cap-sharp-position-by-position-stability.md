# The sharp real-cap stability constant at every base position

[Shannon's path ledger](https://github.com/eliottcassidy2000/math/blob/ecc9d1c927733736982d2193275580dcc8f1be91/research/shannon-gilbreath-near-cap-sharp-binomial-order-all-paths.md) retains a named position. The [Sperner proof of the global constant](https://github.com/eliottcassidy2000/math/blob/2ea807ad92387b0bc89624bccbc026c3aae1d915/research/gilbreath-real-cap-sharp-sperner-stability.md) can retain it as well, and gives an exact bound **separately for every site**. For n≥1 and 0≤i≤n, let d=max(i,n−i). Then the best constant in the depth-n real cone is
```
dist(x_i,{0,M}) ≤ binom(d−1,floor((d−1)/2)) · (M−apex).
```
In particular for n≥3 any interior site is strictly less sensitive than the worst possible endpoint. The loss ledger gives more: if the named site lies on the right of the selected last marked parent then one may replace d by i; on the left one may replace d by n−i. The selected parent itself has constant one.

## Remove the already crossed labels before applying Sperner

Use the notation of the all-path proof. On the right, measure the named site by its distance q=n−i from the outer boundary, and therefore d=i in this oriented frame. A reverse step adds suffix sums, so the ancestor indices for the coefficient at q can only be ≥q. Discard all outer indices 0,…,q−1 throughout the ledger; they can never feed the read. Thus every injection previously reaching R sites now has length max(R−q,0), and one previously reaching R+1 has length max(R+1−q,0).

More explicitly, fix any loss ℓ_r and let k_j be the j-th earlier stay, with R_(k_j)=k_j−j the number of earlier expansions. That stay contributes zero if R_(k_j)≤q, and otherwise
```
binom(n−2−j−q, R_(k_j)−1−q)
```
at the named site. A final injection at step r contributes binom(n−1−s−q, R_r−q) when present and R_r≥q. This is precisely the old antichain construction on [n−1−q]: the j-th family excludes its first j labels and includes the next, with family cardinality R_(k_j)−q; the final family excludes the first s and has cardinality R_r−q. Omitted families impose no condition. For a live family the indicated labels exist, as R_(k_j)>q implies j+1≤n−1−q. The ordered cardinalities are nondecreasing, so the proof of incomparability is unchanged. The sharp coefficient bound for every loss on this side is therefore the central coefficient on n−1−q=i−1 labels. Reflecting gives the left version. Taking the larger of the two site bounds proves the unconditional inequality.

## Sharpness away from the endpoint

Orient the base so that the named site is at distance d from the first endpoint. Put M at that endpoint. In the remaining length-n Newton tail put exactly one positive coefficient a at the middle order r=floor((d−1)/2), making the slot with local index j equal to a binom(j,r). Choose a>0 so small that every tail slot is ≤M/2. The exact forward calculation gives apex M−a, whereas the named site, tail index d−1, has distance to the extremes exactly a binom(d−1,r). This attains the inequality at that prescribed site. The same construction may be reflected for the other half of the row. It also shows why the strongest interior counterexample can use a smaller absolute perturbation than the endpoint counterexample; the optimal *ratio* is what is proved here.

Archive transfers: [the named first-hit cone](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) motivates discarding positions only after fixing the read; [Newton precision](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) gives the matching site-specific extremizer; the [atlas's rooted perspective](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) is the analogous distinction between a local read and a global extremum. This is an exact real-cone result, not a proof about the leading wall at the prime 2.
