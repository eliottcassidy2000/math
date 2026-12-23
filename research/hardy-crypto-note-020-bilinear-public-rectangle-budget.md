# Cyclic 55/223 — 000020: exact resource cost of public bilinear comparison
Source: [pinned fine-grained encryption opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000020-unconditional-pke/README.md), high-level moving-data resource metaphor only. Independent deterministic communication complexity, not encryption or attack analysis.

## Exact scalar theorem
For a nonzero matrix A of rank r over F_q, two parties with independent x,y must publicly compute x^T A y, i.e. the transcript determines the answer to both parties. Count symbols from the q-letter alphabet, worst case, deterministic with any interaction. The exact cost is r+1 symbols. If only one recipient must know the output, r symbols suffice but the public-output lower bound does not automatically apply.

Reduce to dot product on F_q^r by restricting or projecting according to matrix rank. For every monochromatic rectangle X×Y with dot product c, let U,V be affine difference spans and choose representatives x0,y0. Then U orthogonal V, x0 orthogonal V and y0 orthogonal U. Therefore |X||Y|<=q^r always. If c≠0, x0∉U so dim U+dim V<=r−1, giving the sharper EXACT bound q^(r-1). Zero bound attained by complementary orthogonal subspaces; nonzero attained by one x0≠0 and its affine level hyperplane.

A deterministic public transcript partitions inputs into monochromatic rectangles. There are q^r+(q^r-1)q^(r-1) zero pairs and (q^r-1)q^(r-1) of each nonzero output. Hence leaves ≥q^(r-1)+1+(q-1)(q^r-1)>q^r, forcing depth≥r+1 over q-symbol branches. Upper bound: first party sends r coordinates and second sends the result. This is the exact public information budget, not a circuit lower bound.

## Several simultaneous forms: subspace-capacity obstruction
For forms A_1,...,A_k, put W(U)=sum_l A_l^T U for U⊂F_q^m. The largest monochromatic rectangle over ALL output colors has size
    q^max_U [dim U + n − dim W(U)].
Indeed any rectangle's difference spaces satisfy V⊂W(U)^perp, and the zero rectangle U×W(U)^perp attains the bound. Thus a public protocol for the vector-valued output needs at least
    min_U [m−dim U+dim W(U)]
q-symbols (possibly more, as the scalar theorem's extra public-output symbol shows). The minimizer is a quantitative common-kernel obstruction, not the rank of one arbitrary combination.

If the functions are the named products x_i y_j for edges of a bipartite graph, the maximum rectangle exponent is exactly independence number of that bipartite graph: the support of U and support of V must be nonadjacent, and restricting to coordinate subspaces attains the maximum. Hence at least matching number symbols are required even with arbitrarily interactive computation. This gives another literal Hall/capacity bridge, but is only a lower bound for joint public output.

## Replay
All scalar rectangles maximized over every nonempty row subset, with the full set of compatible columns for each color, for (q,r)=(2,1),(2,2),(2,3),(3,1),(3,2),(5,1): 2,255 tests. Largest zero rectangle q^r and each nonzero rectangle q^(r-1), exactly.

## Archive bridges
- [Tate balanced-midline rank budget](https://github.com/eliottcassidy2000/math/blob/a9a656df8d32ef356e47c68443ffd16779dba8cf/research/heraclitus-tate-exchange-balanced-midline-rank-budget.md): user's resource-pigeonhole analogy has a literal colored rectangle capacity obstruction.
- [Erdős40 Hadwiger–Nelson rectangle forcing](https://github.com/eliottcassidy2000/math/blob/a9a656df8d32ef356e47c68443ffd16779dba8cf/05-knowledge/results/erdos40_hadwiger_nelson_rectangle_forcing_20261208/README.md): monochromatic rectangles impose independent geometry even when global color counts match.
- [Weil independent linear quotient inner-product bias](https://github.com/eliottcassidy2000/math/blob/a9a656df8d32ef356e47c68443ffd16779dba8cf/research/weil-crypto149-independent-linear-quotient-inner-product-bias.md): separating quotient rank from joint observability is necessary.
Compare the peer's alternating rank-port capacity: interaction cannot remove a colored-rectangle restriction. Applying to Tate, Chan–Pak or Erdős151 requires a proved reduction, not analogy; none is claimed here.
