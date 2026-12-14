# Transfer rare height-five prime origins to first-wall-failure screens

Start from the [right-edge theorem](https://github.com/eliottcassidy2000/math/commit/e66742deb5df4c5bc4284faa04eada42e350e3d8) and [sparse endpoint signatures](https://github.com/eliottcassidy2000/math/commit/5223c6f9c06f16e3eb09113e838669bb2f3c345c). Refine the latter screen by requiring that the rightmost row-s cell at x=N−s really has height 3 and larger-parent ancestry from a raw 5 (so its bill is 2). A first wall failure from 5 must pass this screen, which need not evaluate the depth-N apex.

**Theorem.** The refined screen has at most X exp(−(1/(2 log 2)+o(1))(log log X)^2) surviving depths N through X, where X is a prime index scale.

On every large dyadic index band [Y,2Y], Ramanujan's upper timing bound s=o(Y) makes the latest odd depth s common to all signatures. Hardy's left endpoint separates their candidate N values by at least s, as in the sparse-signature note. Their certified row-s cells have top supports [N−s,N], disjoint except possibly endpoints. Each actual prime origin index can therefore be charged at most twice in the band.

Ramanujan's lower bound s≫(log log Y)^(1/θ) with θ<1 exceeds the depth floor(log_2(log U/3)) required by [Hadamard's bill-at-most-3 sieve](https://github.com/eliottcassidy2000/math/commit/1aa1cf3baa0f7b34641500104d3e4b48deb97f5b), for every prime value scale U comparable to Y log Y. Each witness has such an initial route by its smaller total bill. Its index is in [Y/2,2Y] for large Y; the corresponding prime values lie in a bounded number of dyadic value bands with U comparable to Y log Y, by the prime number theorem. Their U/log U is O(Y) and log log U=log log Y+o(1). Apply the sieve and the two-to-one charging bound. Summing the index bands above sqrt(X) keeps the exponent since log log Y=log log X+O(1); bound the first sqrt(X) indices trivially.

This bounds depths that survive a constructive local screen. The cheap-origin sieve alone bounds origin locations, not wall depths, and does not imply this without the disjoint terminal supports. The stronger rarity still does not prove that the candidate set is empty.
