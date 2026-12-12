# Sparse two-sided common-neighbor boards are forced to be crosses

2026-12-12. Following [Lagrange's independent local matrix gate](https://github.com/eliottcassidy2000/math/commit/a25b1fc48568429f7fab48d4f2f952ff974dce3f) for the [reported Erdős #584 result](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/erdos-584-strong-c6). An active binary r×c board is called λ-covered when each pair of distinct rows and each pair of distinct columns have at least λ common ones. Both dimensions are at least λ≥2. A cross consists of λ full rows and λ full columns, and zeros on all other cells, giving B=λ(r+c)−λ² ones.

**Theorems.**
- For λ=2 and all r,c≥2 the minimum is 2(r+c)−4. Every minimizer is a cross except for the 4×4 complement of a permutation matrix, also a minimizer. Thus the minimum-support strongly six-cycle-connected bipartite graphs on prescribed active side sizes have an exact classification, by Lagrange's equivalence.
- For general λ≥2 and min(r,c)≥λ², the minimum is B and the cross is unique up to row/column permutations except for the same λ=2, 4×4 case.
- Put c=min(r,c) by transposing. If c>λ(λ+1), a λ-covered board with fewer than B+c−λ(λ+1) ones necessarily contains a full cross. Consequently it is exactly that cross plus some arbitrary ones in the complementary rectangle. This is a gap for avoiding the cross, not an assertion that the bound for avoiding it is sharp.

## A minimum-degree line forces the cross

The pair constraints imply every row and column has weight at least λ. If a row has weight λ, its λ columns are full, by comparing with every other row. The other c−λ columns have weight at least λ; this proves the lower bound B. If any one remaining column has weight exactly λ, its λ rows are full, by comparing with every other column. Thus a cross is contained. This also shows that if a weight-λ line exists on either side and the excess over B is less than min(r,c)−λ, the cross is contained: the nonfull-direction columns/rows cannot all have positive excess. At equality this already classifies the boards with a minimum line. If no such remaining column exists because that dimension is λ, the whole board is full and is itself the cross.

## Boards with no minimum line

Assume r≥c and all rows and columns weigh at least λ+1. Choose a smallest row of weight d. On its d columns, every row contributes at least λ, and that smallest row contributes d, so this strip has at least λr+(d−λ) ones. Every other column contributes at least λ+1; hence the total m satisfies
```
m ≥ λr+(d−λ)+(λ+1)(c−d)
  = B + c − λ(d−λ+1).
```
If m≤B then m/r<2λ, so d≤2λ−1. Therefore m≥B+c−λ². This rules out a non-cross minimizer for c>λ². If c=λ², an extremum without a minimum line needs d=2λ−1; if r>c then B/r<2λ−1, which excludes that. When r=c=λ², equality in average row weight forces every row to weigh 2λ−1. Counting pairs of columns inside rows now requires
```
(2λ−1)(2λ−2) ≥ λ(λ²−1).
```
The difference is −(λ−1)²(λ−2), so λ=2 is the only remaining case. For a 4×4 order-2 board it has three ones per row and column, hence precisely a complement of a permutation matrix. Such a complement has pair overlap two. For λ=2 with c=2 the board is full; with c=3 a board without a weight-two line would be full and have 3r>2r+2 for r≥3. This handles all small widths.

For the gap, assume m<B+c−λ(λ+1). In particular m<(2λ+1)r, so d≤2λ. In the absence of a weight-λ line the same strip inequality gives m≥B+c−λ(λ+1), contradiction. The resulting weight-λ line forces the cross, since the allowed excess is smaller than c−λ. Every added cell outside a cross preserves both pair inequalities, so this describes all boards in the asserted band.

## Local certificate, not a dense-host theorem

At λ=2 the 4×4 exception has no full line in either direction, whereas the cross certifies each pair with the same two hubs. The distinction matters for #584: the finite extremizers use high-degree vertices, hence need not sit in a host that forbids such concentration. This result is a local support minimization and stability statement, not a replacement for the external proof's asymptotic dense-host argument.

The small exact replay examined every binary board for 2≤c≤r≤4. The minimum-pattern counts were 1,1,9,1,18,60 at (r,c)=(2,2),(3,2),(3,3),(4,2),(4,3),(4,4). At 4×4 they split into 36 crosses and 24 permutation complements, as the classification predicts. A 4×4 regular intersection board is thus a positive control that would fail any purported "all minimizers have a full line" test.
