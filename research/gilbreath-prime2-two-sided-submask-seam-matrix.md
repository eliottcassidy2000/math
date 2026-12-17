# Filter both sides of the Gilbreath endpoint matching

The [exact low submask calculation](https://github.com/eliottcassidy2000/math/blob/e907dbabb81dde8ded169a42498cc6ab67d349ca/research/gilbreath-prime2-hall-boolean-submask-endpoint-support.md) can be complemented on the high side. This gives a direct sparse matrix on **physical transformed row and column indices**, rather than a Hall graph whose row vertices are merely formal labels. Equivalently, there is a stronger cut test that can reject a candidate even if the exact-low matching on formal high labels succeeds.

Suppose there are H rows in the physical ribbon and K high differences have already been taken. Each surviving normalized high label (s,d) is the vector h_(s,d)(q)=binom(q+s,d) modulo two, for q=0,…,H−K−1, where d includes the reduction by K. Apply the invertible finite Newton transform to this whole high side, just as on the low side. Its exact coefficient at t is
```
Δ^t h_(s,d)(0) = binom(s,d−t) mod 2,    0≤t<H−K.
```
This is valid for negative s. For example all s in the range of a fixed ribbon may be encoded at a dyadic length W greater than every d: use the representative s mod W, since binom(s,m) mod two depends only on those low bits when m<W. The transformed high support is exactly the unwrapped descending submask list d−submask(s mod W), clipped to 0≤t≤d and t<H−K. Unlike the low direction no circular filter or lost boundary entries are needed here.

## Exact kernel and bounds

Let L_λ be the exact low vector obtained after summing all endpoints with high label λ, including the two low boundary entries if retained. Write G_λ for the transformed high vector above. The exceptional part in the common high and low coordinates is **exactly** the sum over λ of the outer products G_λ ⊗ L_λ. Additions are XOR, including where different high labels now collide. The common ternary remainder continues to cost at most two rank under both transforms.

One can either compute that exceptional matrix over F₂, or use a graph for its rank upper bound. Before XOR cancellation, build a three-layer network:
- one unit-capacity vertex for each high Newton index t;
- one unit-capacity vertex for each actual high label λ;
- one unit-capacity vertex for each low filtered Newton index u;
- edges t→λ and λ→u for exactly the two factor supports.

Any nonzero m-by-m exceptional minor implies m vertex-disjoint paths through the network. Indeed factor the matrix as G·L and apply Cauchy–Binet: a nonzero minor has a nonzero term using m distinct labels. The two determinants in that term each give a matching. It is not enough to match the two shores independently: the matchings must use exactly the same intermediate labels. This test retains the old low Hall obstruction and the new high submask support simultaneously.

In the actual [calibrated terminal collar](https://github.com/eliottcassidy2000/math/blob/2751085811834ad3d46eb107cf9738a0c8a1f2b2/research/gilbreath-prime2-pascal-turn-cancellation-deep-terminal-collar.md), such a network must allow at least **3,933 disjoint paths** when retaining the exact low boundary entries, or **3,931** if dropping them. The proof is the same rank budget as before: 3,935 needed from free clusters, minus two shared remainder directions and, optionally, two deleted columns. This is a necessary route test, not a demonstration that actual primes admit or exclude a route.

For an example of why the middle layer matters, suppose many labels have d below t₀. All of their transformed high supports lie in the first t₀ row positions, even when the labels were distinct and independently reached available low columns. When s≡0 mod W, the high support is smaller still: it is only t=d, if that row is present. More generally, finite differences put both ends in the same submask language, with the *physical* high and low indices at the two ends.
