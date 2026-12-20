# Weighted bounds for both Gilbreath endpoints

The [joint Sperner bound](https://github.com/eliottcassidy2000/math/blob/f428ab7609ba6d853444d7ce1bfad5ecbcfd0524/research/euler-gilbreath-shared-endpoint-sperner-budget.md) and [equality imbalance](https://github.com/eliottcassidy2000/math/blob/7bf2dbdcfe111018709c88e9bc4601e021f13465/research/gilbreath-shared-endpoint-budget-equality-imbalance.md) give a stronger question: how much can both endpoints move at once, not just when the sum is maximal? Every nonnegative directional bound of the same reverse ledger is obtained by one triangular recurrence.

Let n≥2, N=n−1 and orient the cone so the first turn expands to the right. For endpoint distances d_L,d_R and deficit δ, choose nonnegative weights u,v. Then u d_L+v d_R≤δ F(1,0). Here F(e,s) is the best remaining weighted credit for an unspent unit loss. In the following list, omit the last two terms at e+s=N:
```
F(e,s) = max(
  v C(N−s,e),
  u C(N−e,s),
  u C(N−e−1,s−1) + F(e+1,s),
  v C(N−s−1,e−1) + F(e,s+1)
).
```

The first two terms inject now; the last two keep the first-hit credit from a nonterminal step. The first expansion on the right contributes nothing to a future loss. Its own loss has right coefficient 1, already dominated by the first option at (1,0), which gives vN. At e+s=N the last turn can give at most a single unit to the final mark deficit, dominated by the two terminal choices. These facts also cover the endpoint coinciding with the mark. Thus the recurrence optimizes each directional bound exactly over all one-loss ledgers and all turn words; the original inequality follows by summing against the telescoping nonnegative losses. It uses O(n²) grid states.

## An explicit stricter balance inequality at depth 9

With the initial expansion on the right, take u=61 and v=31 at depth 9. The recurrence gives

**61 d_L + 31 d_R ≤ 2259 δ.**

Consequently min(d_L,d_R)≤(2259/92)δ < 25δ, whereas the shared budget alone gives 35δ. At this depth the upper convex boundary for one-loss ledgers has vertices (35,4), (4,65), (1,69), (0,70). The weighted inequality cuts at the first edge. The hull gives a valid bound for real cones; a convex mixture of ledgers on different paths does not establish a sharp real-cone witness, or even attainability on one fixed path.

To reproduce the hull, replace each scalar terminal value by the corresponding coefficient pair, and replace the continuation addition by a translation along the appropriate axis. At each grid state take the convex hull of the union and discard vertices dominated coordinatewise by the upper convex boundary. Nonnegative support functions are preserved by this compression. This is the same distinction as the [rooted observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): keep the named pair before choosing a scalar observation. Synthetic capped cones only, not the prime-2 wall.
