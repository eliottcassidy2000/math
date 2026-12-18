# Two-row rook ambiguity does not suffice in general

The [ten-mark exact census](./heraclitus-dark-circle-ten-mark-eighteen-fixed-two-row-census.md) found a two-row witness for every failing bank at a particular sparse budget. This cannot become an all-bank criterion even at eight labels.

Let G consist of two cliques on s+2 and t+2 vertices, respectively, with exactly two common vertices and no edges between the private shores. Assume s,t≥1. In a [valid rook ambiguity board](./dark-circle-universal-pair-banks-rook-obstruction.md), the two cliques must occupy perpendicular lines. Their two shared vertices therefore occupy the one intersection cell and fill its capacity. The s private vertices on the row clique occupy other columns, two per cell at most, and the t private vertices on the column clique similarly occupy other rows.

Thus, up to exchanging axes, the **minimum board shape is**
```
(1+ceil(t/2)) rows by (1+ceil(s/2)) columns.
```
It is attained by packing the private shores two labels per cell along the respective lines. For s=t=3, two K5s joined along one edge give an eight-mark bank with an ambiguity but **no two-row or two-column witness**. Taking s=t arbitrarily large shows that a fixed cap on the queried grid partitions cannot characterize universal reconstruction.

## Proof of the geometry

Every pair within one clique shares a row or column. If two occupied cells are distinct and in the same row, a third cell adjacent in the rook sense to both must lie in that row (it cannot lie in both distinct columns). The column case is symmetric. A clique of at least three labels has at least two occupied cells by capacity two, so each clique lies in one line. If the lines were parallel, their intersection on the two shared labels forces them to be the same line; as the cliques cover all vertices this makes one partition constant, not a valid ambiguity. The perpendicular placement is therefore both necessary and sufficient.

A direct circle realization puts the shared marks at two antipodes, fixes all points on one private shore and reflects the other shore. The unchanged marks include a point off the reflection axis, so the two embeddings are not globally congruent. In particular the dense-bank guarantee cannot hold at n=2Δ+2 in general: take s=t=Δ, so the missing-edge graph is K_(Δ,Δ) and the displayed bank has zero adversarial distance despite minimum degree Δ+1. This endpoint example does not prove the optimal dense threshold.
