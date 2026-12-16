# Distinct Moore-57 completions must differ on at least 30 rows and 30 columns

**Conditional.** This is about two valid adjacency completions of the *same labeled edge grid*. It is not the separate lower bound on how many matchings must break a proposed block partition in one completion. It strengthens the [16-line spectral trade bound](https://github.com/eliottcassidy2000/abstract-structures/blob/2545be81c0d02f56079a66efcb59e581e3d3812a/abstract-concepts/moore57-grid-trades-at-least-sixteen-rows-and-columns.md) using exact cancellation on each unchanged line instead of aggregate moments.

Let B and B' be the two symmetric cell adjacencies and D=B'−B. Both satisfy B²+B=55I+(J−I)⊗(J−I). Thus

    B'D + DB + D = 0.

Call a cell unchanged if its row in D is zero, and a grid line unchanged if all its cells are unchanged. Fix any changed cell v and put P=N_{B'}(v) minus N_B(v), M=N_B(v) minus N_{B'}(v). Both sets have size s; each uses distinct rows and columns. The occupied row sets of P and M coincide (a changed row matching replaces one neighbor by one), and likewise the occupied column sets coincide.

At an unchanged cell w the identity says

    |N_{B'}(w) ∩ P| = |N_{B'}(w) ∩ M|.

If there are R changed rows, each p in P has precisely one B'-neighbor in each of the 56−R unchanged rows. Each of those neighbors must be adjacent to some m in M, and distinct neighbors require distinct m because p and m have at most one common neighbor. But two different members of M are ineligible: the one in p's row and the one in p's column. They cannot coincide because P and M are disjoint. Sharing a row or column precludes any common neighbor inside the grid, since that pair already has a common neighbor outside the grid. Hence

    56−R ≤ s−2, and s ≤ R−1.

This proves R≥30. The same argument gives C≥30 for the number of changed columns. More precisely every changed cell satisfies s≥58−min(R,C). In particular if either number is 30, every changed cell loses and gains at least 28 neighbors. Each of the 30 affected lines on that axis must consequently have at least 28 of its other matchings changed, so at least 420 matching blocks on that axis differ.

This does not preclude large trades or establish that any trade, or indeed either completion, is realizable.

## A different operation: moving two labels past one another

This gives a concrete answer to the [chart-exchange question](https://app.slack.com/archives/C0CR5PHT4LR/p1797382737029649). It is distinct from changing the adjacency on a fixed chart. In the [double-Gewirtz overlap test](https://github.com/eliottcassidy2000/math/blob/28a525faa6b9e0c308430ba0273c44d11f2353b7/research/moore57-double-gewirtz-edge-overlap-congruence.md), suppose an edge has endpoints with row labels a,b and we exchange just their row labels, keeping the column labels and graphs H and K fixed. The shared edge's doubly marked status is unchanged. Every other change is incident to one of the exchanged cells. Each cell has at most one neighbor per row, and in rows other than a,b the two H neighborhoods have 9 private labels each when H[a,b]=1, and 8 each otherwise (Gewirtz parameters 56,10,0,2). Thus the undirected overlap count changes by at most 18, or 16 when H[a,b]=0. If both before and after counts pass the 200 mod 270 test, the change must be zero. This is a necessary numerical check, not a way to certify a repaired chart: the [perfect chart classification](https://github.com/eliottcassidy2000/math/blob/35fb7b48d4e3725929749aa25064d74bced06036/research/gauss-moore57-exact-two-chart-gap-and-edge-exchanges.md) already rules out the single exchange as a new perfect chart.
