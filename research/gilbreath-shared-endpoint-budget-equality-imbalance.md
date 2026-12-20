# Equality in the shared endpoint budget is necessarily one-sided

[Euler's shared permutation proof](https://github.com/eliottcassidy2000/math/blob/f428ab7609ba6d853444d7ce1bfad5ecbcfd0524/research/euler-gilbreath-shared-endpoint-sperner-budget.md) gives one central-binomial budget for both endpoints. Equality in that proof has a stronger consequence: the smaller endpoint distance can use at most a tiny fraction of the shared budget. In particular, the Newton board is not rivaled by a balanced endpoint extremizer.

Write N=n−1, B=binom(N,floor(N/2)), and δ=M−apex. Assume n≥5. If the endpoint distances d_L,d_R satisfy d_L+d_R=Bδ, then
```
min(d_L,d_R) ≤ b δ,
b=1                         if N is even,
b=(N+1)/2                   if N is odd.
```
For each unit loss the two ledger coefficients at equality are even more restricted. Orient the word so its first turn is an expansion on the right, and call the left coefficient a. Then
```
N=2k:      a ∈ {0,1};
N=2k+1:    a ∈ {0,1,k,k+1}.
```
These are exact lists for the reverse ledger (not claims that every entry is attained by an actual cone with prescribed endpoint values).

## Reading equality in the permutation proof

For a fixed loss, run Euler's growing e-row, s-column rectangle until that loss terminates the read. Each positive first-hit contribution is its probability times binom(N,e) for an added column or times binom(N,s) for an added row. A terminal injection multiplies the probability of an empty rectangle by the binomial for its injection side. Thus a coefficient sum B requires the corresponding rank to be central at every positive event, including the terminal one. A step from e+s≤N has positive first-hit weight if its opposite count is positive, since the corresponding binomial has a valid lower index.

Start with expansions on the right. If the loss terminates before any stay, all its weight is on the right. Otherwise the first stay has positive event weight and the initial number of expansions is a central rank. Until the first left contribution, e is unchanged. An expansion that incurs a left contribution, or an injection on the left, is permitted only at a central value of s. If a terminal event comes earlier, it can only put weight on the right.

For N=2k, a left contribution first becomes possible at (e,s)=(k,k). Only one step remains and the empty-rectangle contribution is exactly 1 in coefficient units. Hence the left coefficient is 0 or 1.

For N=2k+1, the first left contribution can be at (k+1,k), (k,k+1), or (k,k). At either of the first two states, only one step remains and the available coefficient is 1. At (k,k), a terminal left injection has coefficient k+1, while a nonterminal expansion adds k and leaves at most one more unit. If one stays instead, that contributes on the right and leaves at most one unit on the left. These are all options. The small values 0,1 are realized by going to the boundary with all stays after the initial central block and assigning its last unit to either side. The values k,k+1 arise from an extra expansion at (k,k), then either choice for the last unit. When the final marked base is an endpoint, Euler's special direct credit has total at most one for the final deficit, so it cannot create further equality cases for these n.

For a real cone to attain equality, each positive loss must have a maximal coefficient sum, since the inequalities add against the nonnegative telescoping losses. All losses share the same initial orientation, so the coefficient on the side opposite that initial expansion is at most b for each of them. This proves the endpoint imbalance bound.

A quantitative consequence applies without exact equality. Put u=min(d_L,d_R). For any cone at these depths,
```
d_L+d_R ≤ Bδ − max(0,u−bδ)/(B−b).
```
Indeed let η be the sum of the losses with nonmaximal coefficient sum in the ledger. Their integral coefficient sums are at most B−1, hence d_L+d_R≤Bδ−η. The endpoint opposite the first expansion has coefficient at most b on the other losses and at most B on these, so u≤bδ+(B−b)η. This separates exact stability from a two-sided near-extremizer.

Archive transfers: the [site-specific bound](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md) keeps named positions; the [online measured-loss ledger](https://github.com/eliottcassidy2000/math/blob/47e46a9837ed52d6d01879ce0db9bd03b39a9097/research/gilbreath-real-cap-weighted-online-site-test.md) separates already spent losses from those still available; the [rooted-perspective atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes equality of a scalar certificate from equality of its marked components. Synthetic real cones only; no prime-wall claim.
