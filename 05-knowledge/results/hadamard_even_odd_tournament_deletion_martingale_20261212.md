# Odd/even regular tournament deletion is a reverse martingale on motif densities

The [named deletion bijection and triangle residual](https://github.com/eliottcassidy2000/math/commit/c40311de7943c15cdcb80dc5c0acc3794b26c4e8) gives two distinct observation models. Let N=2m+1, draw a uniform labeled regular tournament R on N labels, and delete a uniformly selected vertex V, independent of R. Normalize the remaining labels uniformly if desired and call the even tournament E. Its law is uniform on labeled near-regular boards: deleting a prescribed label is a bijection, since outdegree m−1 vertices must point to the added vertex and outdegree m vertices must be pointed at by it.

## Sampling one motif: parity is exactly invisible at paired sizes

For each t≤N−1, the law of the entire labeled tournament induced by an ordered uniformly sampled distinct t-tuple is identical in R and E. Indeed exchangeability of R makes the law on *any fixed* ordered tuple of distinct old labels the same, and selecting a random ordered tuple from the surviving labels yields a uniform ordered distinct tuple of the N labels after averaging V. This is equality, not only an O(t/N) comparison of expectations. It applies simultaneously to all arc, path, cycle, and signed-triangle counts read from the sampled board.

In particular for N=2m+1≥5, the cyclic triangle sampling probability is precisely the same in the adjacent pair:
```
d_C3(R)=d_C3(E)=(N+1)/(4(N−2)).
```
This does not contradict the n/8 deficit from the *formal regular value at the same even n*. The normalization and the change in size cancel that deficit exactly at paired sizes.

## Comparing whole-board motif frequencies: the variance goes up under deletion

Let D_t(T) be the vector of induced densities for all tournament types on t vertices. Then
```
E[D_t(E) | R] = D_t(R).
```
This is a double count: every t-set is present in exactly N−t of the N vertex deletions, and (N−t) binom(N,t)=N binom(N−1,t). Consequently D_t(R) is below D_t(E) in convex order. For any fixed linear motif statistic f, writing d_f for its average,
```
Var(d_f(E))−Var(d_f(R)) = E[Var(d_f(E)|R)] ≥ 0.
```
For f valued in [0,1], |d_f(E)−d_f(R)|≤t/N pointwise, since the fraction of original t-sets touching the deleted vertex is t/N. Hence the variance gap is at most (t/N)². At vector level the covariance difference is positive semidefinite, and the entire density profile has total variation distance at most t/N under the same coupling (compare the empirical probability distributions, not their laws).

The inequality can genuinely be strict. In the regular seven-vertex tournament with outgoing bit rows [100,97,82,7,11,28,56], take f=1 for a four-vertex subtournament with five Hamiltonian paths. Exactly 24 of the 35 original quartets qualify. Deleting label 2 leaves 12 of 15 qualifying; deleting any other label leaves 10 of 15. Direct path enumeration verifies the counts, so conditional and hence unconditional extra variance is positive. The endpoint distinction is therefore not a one-motif bias. It lives in how the correlated local samples are distributed across the full board.
