# Thinning the centers on one exterior

**PROVED.** For arbitrary reciprocal matching tables of girth at least five on 53 branches of 56 slots, let $M$ be the missing-pair graph. Fix two target branches $A,C$. Any four of the other 51 branches as centers recover the exact common witnesses of **all edges** across $A,C$ simultaneously. This uses all 55 baseline comparisons per center. The [seven-center test](../moore57_tips_20261228/PROBE.md#an-edge-and-its-common-neighbors) costs less for a single edge. Here the transport from $A$ to $C$ via each chosen center is given.

For a row $y$ outside $A,C$ put $U=M(y)\cap A$ and $V=M(y)\cap C$. Each has size four. On each transport edge $uv$ the readings give
$$
                   1_U(u)-1_V(v)
$$
by [baseline recovery](QUARTETS.md#signed-data), relabeling by the center in use. The strip $M[A,C]$ itself can be taken from the readings on $A$. For any $x\in A$ use the center gauge and recover the function
$4[x=A_t]-M(x,C_t)$ from its 55 differences and sum zero.

The union of the chosen transports is a regular simple bipartite graph by girth. Any two candidate assignments to $U,V$ differ by a constant on each component. A nonzero change replaces a fully occupied component by an empty one or vice versa. A component has equal width on the two sides, at least the number of centers. With four centers ambiguity therefore requires that all four occupied slots on each side form a complete $K_{4,4}$ of transport edges. This witnesses no $M$-edge at all. The same holds for the alternative assignment. Thus the common-witness lists are invariant.

After any three centers one can also choose a fourth recovering both entire strips $M[:,A],M[:,C]$. A width-four component after adding a center had to be one already, since each old component has width at least three. There are at most fourteen such components. Each excludes at most one of the 48 remaining centers, since its internal unused edges form a single perfect matching and transports are disjoint.

## Most triples can be tested directly

At least $9401$ of the $\binom{51}3=20825$ triples recover both entire strips. For a fixed $y$ color $U\times V$ by the 51 possible transports, leaving other edges blank. Any ambiguity requires a fully occupied component of width three or four. In the first case a $3\times3$ subsquare uses exactly the three colors, each once per row and column. Two such subsquares overlap in at least a $2\times2$ square, which already exhibits all three colors because two rows of a Latin square of order three cannot interchange two entries while agreeing on the third. Thus they use the same colors, and intersecting components coincide. Moreover no outside color can be a perfect matching on $U\times V$, since it would have to send all three rows into one remaining column. At most one subsquare color can be perfect, as it must use the last corner. Hence such a subsquare allows just one bad triple.

In its absence a bad triple needs three perfect colors. There are at most four such colors, giving at most four triples per row. Subtracting $4\cdot51\cdot56$ gives the claim. Under a completion each true row witnesses an $M$-edge across $A,C$, via any of the four erased neighbors. Hence at most three colors can be perfect and the full-strip lower bound improves to $20825-51\cdot56=17969$.
