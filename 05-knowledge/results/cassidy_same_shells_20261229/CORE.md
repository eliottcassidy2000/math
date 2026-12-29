# All four isolation counts occur in partial matching systems

**FINITE-EXACT.** For each $s=0,1,2,3$ the [construction](core.py) realizes the entire induced graph required on the 318 signed vertices in the [159 case](EQUALITY.md#how-159-constrains-the-53-branches). It has the twelve matchings of size 52 and degree counts $s,12-2s,306+s$ at degrees $0,2,4$. This preserves the actual 53 branch labels, with three vertices of each sign per branch.

The four graphs have all 3,250 vertices, the root and all parent edges, all six erased matching tables, and the complete neighborhoods of the twelve marked erased slots. They have girth at least five. Between any two branches the supplied edges form a partial matching. Each exterior row has equal numbers of **assigned** neighbors of each sign. All six routes to the $A,C$ marks are supplied at each signed vertex and at all fifty unsigned vertices on each of twelve further observed branch positions, for 918 rows in total. Here the twelve positions are among the same 53 branches.

## Construction

Use the six erased tables in [the internal construction](EQUALITY.md#what-the-erased-graph-alone-allows) with $t=3$. Represent a signed row by $(a,i,x)$ where $a=0,1$ means $A,C$, $i$ is the mark index modulo three and $0\le x<53$ is the retained branch.

For each signed line indexed $(a,i)$ prescribe the locations of its two intersections with $B_{i+1}$ and $E_{i-1}$. Read consecutive pairs from
$$
 (20,15,\ 1,40,\ 37,13,\ 25,31,\ 30,49,\ 3,5)
$$
in order $A_0,C_0,A_1,C_1,A_2,C_2$. On $A_i$ for $i<s$ replace the second location by the first, making that position isolated among signed rows. For the remaining indices the two auxiliary lines still need a common row. Use one unsigned row with one positive and one negative contact, as specified in the checker.

For each of the twelve pairs of signed lines of different indices, remove the two endpoints forbidden by these intersections, one from each line. Match the remaining sites by alternating-path augmentation, permitting an edge only if its endpoints were farther than three apart before this matching. After each matching update the graph. Complete the auxiliary lines with fresh unsigned rows. Finally, for each of the first twelve retained branches and each of the six signed lines, match the unsigned rows still needing a route to that mark against positions on the signed line still lacking a contact in that branch. Use the same distance test.

The checker verifies the final graphs directly, rejecting repeated branch contacts, triangles and repeated middle vertices for any pair. It counts all twelve signed matchings and checks the six routes and signed sums above. Run `python3 -B core.py | diff -u core.out -` for the [output](core.out).

These examples rule out a contradiction from the indicated local requirements alone. Most of the exterior tables and most contacts to the unmarked erased slots are still unspecified. No completion or extendibility is claimed.
