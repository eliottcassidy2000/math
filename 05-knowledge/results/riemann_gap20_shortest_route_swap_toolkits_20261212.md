# A common swap toolkit for every gap-20 cross-peak geodesic

The [physical geodesic result](https://github.com/eliottcassidy2000/math/commit/f1f1efc0c165e81f680bd5138dbc54ee235923d3) gives all 130 cross-component pairs a shortest route with at most two temporary deletions and without exceeding the worse endpoint’s binary depth. The [exact-wheel route census](https://github.com/eliottcassidy2000/math/commit/9687d28c3db80433e14bd77a7e19aaf5d50e8071) shows that adding 103 and 127 to 89# preserves these distances but loses routes. Here is a different exact measure of that loss: **the minimum shared toolkit of swap types** sufficient to realize at least one shortest route for each of those 130 pairs.

| Allowed boards | Unordered pairs of positions allowed to swap | Absolute swap lengths allowed |
|---|---:|---:|
| All marked admissible boards | 12 | 11 |
| Exact 89# images with 103 and 127 added | 18 | 18 |

Single deletions and insertions are always allowed; “free” in this optimization means they do not consume a swap label, not that they cost zero physical actions. All six marked base words and the endpoint depth bound are retained. The positions and lengths here use **ordinary offsets**. The length-only model admits a swap at any position if its absolute displacement belongs to the toolkit. It is weaker than the literal-pair model, yet it buys no reduction on the lifted wheel. These are physical-board geodesics, not coherent address paths with simultaneous CRT dial costs.

An optimal literal toolkit in the unrestricted residue model is
```
(16,1054) (36,78) (594,1054) (706,1054) (1054,1114) (1054,1458)
(504,1176) (804,1176) (1078,1176) (540,1176) (960,1176) (148,1176).
```
The lift forces ten literal swaps individually: each appears in every shortest route for at least one peak pair. One of them, (36,78), is forced even with all admissible boards. Therefore a toolkit robust to arbitrary one-swap-type loss cannot exist. If those ten individually forced types are instead protected, then **27 literal swap types** are necessary and sufficient on the lift to tolerate the loss of any other one type. This is a shared-tool failure, not an intermediate-board erasure: a lost label removes every physical edge of that swap type.

## From paths to a small disjunction of swap sets

For endpoints differing by d sites on each side, a shortest cross path costs d+2. Equality in the physical lower bound gives two insertions, two deletions and d−2 swaps, with each differing site flipped once and every common site fixed. Thus only the monotone Boolean face is needed. At each state a distance recursion retains just the arcs decreasing the remaining distance. In a second register it keeps the distinct **sets of swap labels**, not the number of routes. The 130 rows contain 4,528 distinct sets counted with their row labels in the admissible model, and 562 in the lifted wheel. Every set has size one, two, or three.

A toolkit works iff it contains at least one complete option in every row. An option containing another in the same row is redundant. One entire row is redundant if each option of another row already includes an option of it. If a label appears in every option of any row, force it and remove it from the remaining tests. The solver then branches on including or excluding a single remaining label. A lower bound greedily collects rows whose remaining label supports are pairwise disjoint and adds each row's minimum residual option size. It is only a pruning bound; the search otherwise exhausts both branches. For the one-loss calculation, delete the protected labels from option masks and, for each unprotected label in each row, add the row of options that do not contain that label. Satisfying all these rows is exactly the stated robustness requirement.

For exact wheel membership, a prime contributes one complete residue class in the envelope, which must be a subset of the desired omission mask. Union-DP over those class choices tests whether the mask is realized. The toolkit does not presume the same CRT address survives consecutive boards, and it does not assert any actual prime realization.

## Archive connections

- [Opening Hamilton cycles by a tournament metagraph generator](https://github.com/eliottcassidy2000/math/commit/2eb9fb3ff45c0a8d044eddb25b1802113b5bf048) separates the label of a move from how many paths it creates. Here each geodesic contributes a small move set, not its route count.
- [The rational Rule 30 penny honeycomb](https://github.com/eliottcassidy2000/math/commit/537a71177dbcb7adc06bf01e9293f14f89c5de8d) keeps literal edge families under a geometric realization. The two toolkit columns likewise distinguish a literal contact from its displacement alone.
- [Pentagonal tournament phase checksum](https://github.com/eliottcassidy2000/math/commit/b21f8be3ccc7de3dd050cc2dbb8b2c2913048b5c) suggested using one shared read at several local choices. Here the same optimization is an exact disjunction of physical route signatures.

## Exact replay

Use the public [peak distance generator](https://github.com/eliottcassidy2000/math/commit/f1f1efc0c165e81f680bd5138dbc54ee235923d3) up to, but not including, `const le=`. Append the code below. The returned `results` holds witnesses in order: lifted positions, lifted lengths, unrestricted positions, unrestricted lengths, and the robust lifted position toolkit.
```js
undefined```
