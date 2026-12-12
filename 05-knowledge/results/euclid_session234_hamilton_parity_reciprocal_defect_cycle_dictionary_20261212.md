# Hamilton-path parity is a packing of defect cycles

Archive reopening: [Session 234](https://github.com/eliottcassidy2000/math/blob/main/00-navigation/S234.md) distinguishes tournaments from loopless semicomplete binary matrices, especially for totals 7 and 21. There is an exact parity dictionary for this boundary.

For a loopless semicomplete digraph D, mark every reciprocal pair. The number of vertex-distinct directed Hamiltonian paths is congruent modulo 2 to the number of collections of pairwise vertex-disjoint simple directed cycles in which **every cycle uses a marked pair**. Include the empty collection. A marked two-cycle counts once, with cyclic rotation forgotten. No non-marked cycle participates. More generally for any loopless digraph, toggle both directions at every reciprocal or missing pair, giving D^*. Use the cycles of D and D^* that are not present in both, and take collections with disjoint vertices. This gives the same parity formula and isolates precisely the pairs failing the tournament relation.

## Determinant proof

Work over F_2 in the square-zero vertex ring F_2[x_1,...,x_n]/(x_i^2), with X diagonal in the x_i. Let A be the adjacency, A^* the toggled adjacency, and J the all-ones matrix. The full squarefree coefficient in the walk series W_D is the Hamilton-path parity. [Irving and Omar's walk determinant identity](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v32i4p43/pdf/#page=5), Lemma 1, gives W_D=det(I+X(J-A))/det(I+XA). The defining toggle is exactly J-A=I+(A^*)^T in characteristic two. Transpose and interchange diagonal factors inside the determinant; using X^2=0 gives

    det(I+X(J-A)) = det(I+X+XA^*)
                    = det(I+X) det(I+XA^*).

For any adjacency C with zero diagonal, det(I+XC) factors in this ring as

    product_(simple directed cycles c of C) (1 + x_(V(c))).

Indeed the determinant expansion chooses vertex-disjoint directed cycles, and the product expansion discards overlapping cycles by square-zero. Signs do not matter in characteristic two. Each factor is its own inverse. Thus the cycles shared by A and A^* cancel in the determinant ratio, and only cycles touching a toggled pair remain. Multiplying by det(I+X)=product_i(1+x_i) fills unused vertices uniquely; the full squarefree coefficient counts each disjoint collection once. For a semicomplete digraph D^* simply deletes both directions of every reciprocal pair, so the surviving cycles are exactly the cycles of D using those pairs.

## Consequences

- A tournament has no defects; only the empty collection contributes, recovering Rédei parity.
- If all reciprocal pairs meet a marked set of t vertices, collections use at most t cycles. Thus the parity reduces to a bounded-number packing when defects have a small vertex cover, even if there are many unmarked vertices.
- With exactly one reciprocal pair uv, the empty collection cancels the marked two-cycle. The parity becomes the number of all simple u→v and v→u paths (of any length) after deleting both arcs uv and vu. These are the long marked cycles with their marked closing arc removed. This is not full Hamilton count or a claimed Chan–Pak extension.
- For a semicomplete D, parity is also the same after deleting all reciprocal arcs, by Berge complement parity and reversal: the two loopless graphs are complementary up to transpose and irrelevant diagonal loops. The packing formula makes the remaining cycle witness explicit.

An exact directed-mask replay checked the one-mark formula on all 16,933 orientations of the other pairs through six labelled vertices (one fixed labelled reciprocal pair). No counterexamples.
