# Unpaired simplex gluing: tetrahedral edges and the projective plane

The [complement-paired Hadamard equivalence](./project-zeros-odd-simplex-paired-bank-hadamard-equivalence.md) applies only when negative rows must come in named pairs. The unpaired optimum on 2n rows, for odd n≥3, is exactly a 2-(n+1,(n+1)/2,(n−1)/2) block design (repeated blocks allowed a priori). This places the 3→5 change in actual geometry: at three columns the blocks are the edges of a tetrahedron; at five they are uniquely the ten faces of the six-vertex triangulation of the real projective plane. At five no two rows can be complements. Moreover a Hadamard matrix of order 2(n+1) suffices for the unpaired optimum; order n+1 is not necessary.

## Exact conversion

Let V be a fair bank of 2n signs per column, with balanced row sums ±1 and with pair disagreement n+1. Thus VᵀV=2(n+1)I−2J. Adjoin a column −V1, which is again a sign column, and call the result W. Its column totals are zero by fairness of V. Its old columns have dot product −2 with the new column because VᵀV1=2·1. Every row now has equal numbers of each sign. The positive supports are blocks of size (n+1)/2, with each point in n blocks and each pair in (n−1)/2 (columns with dot product −2 and zero sum have (n−1)/2 joint + positions).

Conversely the design parameters imply 2n blocks and replication n. Encode incidence by ±1 and remove any column. The removed sign is exactly minus the row sum, so this is an inverse with a named extra point. Other choices of deleted point are literal changes of perspective, not extra designs.

For sufficiency, take a Hadamard matrix of order 2(n+1), make the first row all +, retain exactly the n+1 columns where any chosen second row is −, and remove those two rows. The remaining column sums vanish because the full columns are orthogonal to the normalized first column **if it is all +**; one may normalize the first column as well and choose a second row with + in that first column, so the first column is outside the retained shore. The canceled top two entries sum to zero. The remaining Gram is 2(n+1)I−2J, which annihilates 1, hence every row is balanced. This gives the desired W without needing complementary rows.

## The rigid 3→5 transition

For n=3 we simply have every 2-subset of four points. For n=5 the parameters are 2-(6,3,2). A repeated triple would saturate its three internal pairs. None of the remaining eight triples could meet its set twice, but its three points need another 3·(5−2)=9 incidences. Thus all triples are distinct. Each point-link is a simple 2-regular graph on five vertices, hence a 5-cycle. The resulting simplicial complex is a connected closed surface with Euler characteristic 6−15+10=1, so it is RP².

This also proves uniqueness without any classification of designs. Name the sixth point ∞ and its link a labeled pentagon. The five triples not through ∞ use exactly five pentagon edges in total, since every edge inside that pentagon lies in one additional triangle. Each triple contains at least one pentagon edge (independence number two), hence exactly one. Every pentagon edge belongs to exactly one triple with exactly that single edge: choose the unique third vertex nonadjacent to either endpoint. This forces all ten faces. The opposite of a triple through ∞ consists of three successive pentagon vertices and has two pentagon edges, so it is not a block. Thus the complement-pair rule would discard every possible match.

This is an exact unpaired design model for the repair, not a general construction of an absolute shtuka. The n=5 surface is also a concrete case where a balanced collection of views exists but requiring an antipodal identification in the same collection breaks it.
