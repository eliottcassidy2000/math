# Arbitrarily large exact denominator holes in the deck model

Extends the [five-sheet halving witness](https://github.com/eliottcassidy2000/math/blob/c6027b40fe414537bfd6516507d79228665b38d6/research/determinant-cover-five-sheet-genuine-positive-orientation-hole.md). For every integer q≥2, there is a stock with 2q+2 distinct relative labels on 2q+1 sheets. Its columns generate the entire integer margin lattice. An integral margin in its fractional packing polytope can be realized after scaling stock and margin by h exactly when q divides h.

Use columns a,b,u_1,…,u_q,v_1,…,v_q, first matrix row all ones, and the following 2q binary rows (specified by their supports):
- {u_i,v_1} for 1≤i≤q;
- {u_1,v_j} for 2≤j≤q;
- {a,v_1,…,v_q}.

All columns are different, including b whose relative label is zero. Write A for the matrix. Deleting column u_1 gives a unimodular matrix: the paired rows solve v_j first, then u_i (i≥2), the last relative row solves a, and the total solves b, all with integer coefficients. The kernel is the real span of w=(q,−q,1,…,1,−1,…,−1).

Give every column unit capacity. Take fractional vector z with a=b=0, all u_i=1/q and all v_j=(q−1)/q. Its margins are integral: total q, every paired sum 1, last sum q−1. Every real solution to Ax=hAz has form hz+t w. Nonnegativity on a and b forces t=0; upper bounds hold for hz. Thus this bounded fiber is a singleton for every h>0, with its unique point integral exactly for q|h. In particular one cannot globally pay for row orientation by a fixed power of two, despite full integer lattice generation in each dimension.

Geometric scope: this is the abstract deck-packing model, not an assertion about the actual sextic. The two zero coordinates select a positive face whose columns span a proper sublattice in that face; checking the whole signed lattice erases it.
