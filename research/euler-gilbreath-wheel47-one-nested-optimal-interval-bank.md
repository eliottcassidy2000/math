# One fourteen-interval bank attains the whole optimal deadline staircase

Use the 262,144-gap coarse wheel through 47 and [Shannon's exact staircase and named cut fixtures](https://github.com/eliottcassidy2000/math/blob/d806153a5c1293a0df1ccdf021fc4d270447ef93/research/shannon-gilbreath-wheel47-sharp-interval-deadline-staircase-80-128.md). A single bank, with an explicit order, attains every individual optimum from row 80 through row 128. No interval needs replacing when a requested deadline changes.

The following are (negative cut, other endpoint), in **purchase order**. Physical intervals run from the smaller cut to the larger. Query whether each half-gap sum equals its own actual residue mod 3, taking that residue from the known prime fixture. Endpoint 0 is the neutral starting cut; all other second endpoints are positive whenever their mate is needed, as detailed below.

    224659  149686
    149679  149687
    202317  104065
    31554   157674
    104073  225278
    235564  104077
    141332  235563
    189715  126171
    100985  161445
    256419  163628
    99445   225965
    152542  225970
    161438  0
    235590  0

Use the first k entries with k given by the staircase. For each plateau the first k negative endpoints are exactly that plateau's certified negative cuts. Each required positive cut also appears among these k second endpoints. Direct set containment suffices since the reference sum pins both cuts individually: their displacements are of opposite signs or one is identically zero. Here 149686 is a positive cut from row 114 onward; 149687 and 104065 are earlier positive marks covered by the adjacent entries.

**One additional cut profile needs checking, not a new row replay.** The first purchased interval uses 149686 even at earlier depths. The cut's possible displacements depend only on the full coarse wheel, not on the deadline. Shannon's verification at row 114 already checks its sign across *all* 110,284 nonempty local choices, so the same opposite-sign guarantee holds from row 80 on. The same applies to any other second endpoint absent from an earlier proof bank.

This pairing follows from matching positive marks to negative cuts with no earlier expiration. The last three negative cuts close the special swap: use 149686 with 224659 for the final one-bit stage, use 149687 with 149679 to cover the row 97 stage, and use 104065 with 202317. After those matches, the remaining positives greedily fit against the unassigned negative lifetime slots. The previous lower bounds establish that every prefix cardinality is optimal. The row 80 eight-gap obstruction is included via the original signed cut verification. This is a nested finite certificate, not a new verification cutoff or infinite theorem.
