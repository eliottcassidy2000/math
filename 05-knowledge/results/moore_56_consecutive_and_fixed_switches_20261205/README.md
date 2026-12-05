# The 56-slot edge chart and growing pieces behind a fixed two-switch gate

Follow-up to [the ternary gate](../odd_polygon_transport_20261205/TERNARY-SEAM-GATES.md), [the signed meeting and repeat bound](../odd_polygon_transport_20261205/SIGNED-FERMAT-MEETING.md), and [the square-return obstruction](../odd_polygon_transport_20261205/MOORE-SHORT-GRAPH-170.md). Three kinds of address must be kept separate: a slot in a graph, an integer on a Collatz itinerary, and the count of Hamiltonian paths in a tournament.

## 1. A degree-57 Moore edge chart cannot carry stable packets of seven or eight

Assume a degree-57 diameter-two Moore graph, fix an edge $uv$, and label the other 56 neighbors of $u$ by rows and the other 56 neighbors of $v$ by columns. These sets are disjoint; a row neighbor and a column neighbor cannot be adjacent, because that would make a square with $uv$. Each such pair has a unique common neighbor, giving the $56^2$ grid vertices outside the two closed neighborhoods. Conversely, each outside vertex has exactly one neighbor on each side. Let $B$ be the adjacency on the grid. Its edges between any distinct pair of rows form a perfect matching. Indeed, from a grid vertex to another row anchor the unique two-step route must go via a grid neighbor in that row. The same holds for columns. Each grid vertex has 55 grid neighbors.

Write $R,C$ for the grid-to-row and grid-to-column membership matrices. The Moore adjacency equation restricted to this grid gives
$$B^2+B-56I=J-RR^\top-CC^\top.$$
On constants $B$ acts by 55; on the sum-zero row and column spaces it acts by $-1$; on the joint orthogonal complement its only possible eigenvalues are $7,-8$. The row and column zero-sum spaces are orthogonal, and together they are the full $-1$ eigenspace.

Suppose each row has a partition into $b$ packets and every row-to-row matching sends packets onto packets. The space $W$ of functions constant on those row packets is $B$-invariant. Since $B$ is symmetric, spectral projection onto the $-1$ eigenspace preserves $W$. So does projection onto the row zero-sum space, since that space is contained in $W$. Subtract to see that projection onto the column zero-sum space preserves $W$. For the indicator of a packet with column set $S$ in one row, its column projection is the function $(1_S-|S|/56)/56$ repeated in *every* row. Therefore $S$ is a union of packets in every row. Applying this to every packet forces the row partitions to coincide in the column coordinate; alignment is a consequence, not an assumption.

Now restrict $B$ to $W$, of dimension $56b$. The trace is zero in the packet basis since there are no within-row edges. One eigenvalue is 55, the $-1$ multiplicity is $55+(b-1)$, and the other $55(b-1)$ dimensions split between $7$ and $-8$. If $m$ is the multiplicity of 7, then
$$0=55-(54+b)+7m-8(55(b-1)-m),\qquad 15m=441(b-1).$$
Hence $b\equiv1\pmod5$. Equal packet sizes also require $b\mid56$, leaving only $b=1,56$. This rules out both seven packets of eight and eight packets of seven, even if the proposed partitions originally differ from row to row.

In group language the closed transports at a row act **primitively** on its 56 slots. Transitivity follows from connectedness of $B$, since 55 has multiplicity one; an invariant block system at one row can be carried to every other row and would give the excluded partition. The transport group is therefore nonsolvable: a finite solvable primitive permutation group has a minimal normal elementary abelian subgroup whose transitive action is regular, so the degree must be a prime power. This does not require the transport permutations to be graph automorphisms. Nor does it rule out the graph. It rules out coherent packet factorization in every edge chart. The arithmetic hinge is the consecutive eigenvalue magnitudes: $56=7\cdot8$, and $7+8=15$ is the multiplicity denominator.

## 2. The square-sum handoff is between two consecutive endpoints, not an edge

On $1,\ldots,12$ the square-sum graph is a forest with components of orders $3,4,5$. Vertices 13 and 14 join pieces; vertex 15 connects 1 and 10 and creates the unique pentagon $1,15,10,6,3,1$. The unique spanning path up to reversal on $1,\ldots,15$ is
$$8,1,15,10,6,3,13,12,4,5,11,14,2,7,9.$$
It is forced on the pentagon because the two longer branches enter at 1 and 3; it must use the four-edge side rather than their shared edge. A **formal** 8–9 closure gives a theta with branch lengths 1, 4, 11 and cycle lengths 5, 12, 15. This explains 5 and 12 without granting an actual edge: $8+9=17$, not a square.

Consecutive positive labels $x,x+1$ have no square-sum common neighbor: the two squares would differ by one, impossible since both sums are greater than one. For 8 and 9 the first three-edge detour appears at height 41: $8,41,40,9$, with sums 49,81,49. Below 41 the eligible first interior labels are 1,17,28 and the eligible second labels are 7,16,27,40; no pair sums to a square. Equal outer squares on a detour in general give $2q^2-r^2=2x+1$ and intermediate labels $q^2-x,q^2-x-1$. Multiplication by $3+2\sqrt2$ gives infinitely many larger such detours from any solution with positive coordinates. For $x=8$ it sends $(r,q)=(9,7)$ to $(55,39)$. Unlike the arithmetic graph, a Moore chart must give a two-edge route to every nonadjacent pair: if the consecutive labels $x,x+1$ also have nonsquare sum $2x+1$, assigning them to two Moore vertices is incompatible with supporting *all* Moore edges on square sums.

## 3. Keep the switches, change the growing tournament

Use the six-site board masks $(20,57,2,5,12,29)$, toggles $\{1,3\}$ and then $\{2,4\}$, and replace vertex 0 by a nonempty tournament $U$ with uniform comparisons to the five outside vertices. For $r=1,2,3$, let $Q_U(r)$ count choices of $r$ labeled, possibly empty directed paths that partition the vertices. A nonempty color must be given an actual Hamiltonian order of its assigned subset. Preserving the labels distinguishes the multiple excursions through the growing piece. Inclusion-exclusion, using the established outside skeleton profiles $(27,21,4),(29,21,4),(31,21,4)$, gives
$$H_j(U)=4Q_U(3)+9Q_U(2)+(-3+2j)Q_U(1),\qquad j=0,1,2.$$
Thus both switches survive for *every* growing tournament and add exactly $2H(U)$. The unscaled gain $+2$ forces $H(U)=1$ in this architecture, hence $U$ transitive (a cyclic strong component has at least three Hamiltonian paths, and counts multiply over strong components). The two exact unit-gain switches cannot be made to read a richer internally wired uniform piece without changing the outer signature. Dividing by $H(U)$ normalizes the gains but does not realize the quotients as Hamiltonian counts.

The transfer is multiplicative at each $r$ under an ordered join: the $r$ colors concatenate their directed paths across the join independently. A transitive $k$-chain contributes $r^k$; a cyclic triangle contributes $r^3+2r$. With $k$ chain vertices and $j$ ordered triangles the height is
$$4\cdot3^k33^j+9\cdot2^k12^j-3\cdot3^j,$$
with both genuine arc gains $2\cdot3^j$. This provides two independent growth knobs, with a known gain price.

For a second variation take the strong six-site tournament with masks $(40,1,3,6,15,30)$ or its converse. Their sorted score multisets differ, so the two blocks are nonisomorphic. Their $Q(r)$ coincide for every $r$ by reversing all colored paths. Direct counts for $r=1,2,3$ are $(19,256,1611)$. Ordered-join $L$ choices of these blocks and one $k$-chain. The order of the nontrivial strong components decodes the $L$ bits without vertex labels, but the three heights are independent of all $L$ bits:
$$4\cdot3^k1611^L+9\cdot2^k256^L+(-3+2j)19^L,\qquad j=0,1,2.$$
This makes a distinction precise: increasing size really does allow the growing piece to store the address, but the two switches can be completely blind to the stored data. The marked module is the decoder boundary.

I also tested a second transitive clone expansion at each of the five other original sites (all clones following the comparison of the relevant core version). Write $R_2(k)=2^k-2$, $R_3(k)=3^k-3\cdot2^k+3$. Sites 1 and 4 break the second gain; sites 2 and 3 break the first; site 5 gives gains
$$2+(3+R_2(k))R_2(\ell),\qquad 2-(1+R_2(k))R_2(\ell).$$
For $k,\ell\ge2$ one switch goes down in all five cases. At site 5 the total is $4+2R_2(\ell)=2^{\ell+1}$ independently of $k$, despite the large opposite individual changes. Changes involving the other sites are templates with expanded endpoints, not necessarily single flips in the expanded board; their negative count differences also rule out using them as monotone replacements. Site 5 itself is not an endpoint of either flip.

## 4. Exact least address for the repeated minus itinerary

Use the shortcut map $x/2$ on even $x$, $(3x-1)/2$ on odd $x$. The parity word $1110$ has map $(27x-19)/16$. For $L$ laps followed by another odd start, the unique legal residue is $11x=19\bmod 2\cdot16^L$. The least positive address and terminal value are
$$x_L=\frac{19+2c_L16^L}{11},\qquad y_L=\frac{19+2c_L27^L}{11},$$
where $c_L=8,6,10,2,7$ periodically starting at $L=1$. The modulus asks for the next start bit as well; without that bit the modulus is $16^L$. Initial $x_L$: 25, 281, 7449, 23833, 1334553. The growing pieces can store the finite itinerary, but the only rational point with that parity itinerary forever is $19/11$, not an integer. For a direct obstruction to conflating the two clocks, for $k\ge4$ the old unit-gain rail $4\cdot3^k+9\cdot2^k-3+j'$ with $j'=0,2,4$ can meet $x_L\equiv9\bmod16$ only at $j'=0$ and odd $k$. That branch is divisible by 3; $x_L$ is not for $L\equiv1,2,4\bmod5$. So infinitely many least addresses are missed by all three old rails, independently of the length selector. For $L\ge3$ the three shorter gates are below the least address. This misses no integer in the logical sense of Chan–Pak: it is a restriction on this particular family, not on all tournaments.

**Next proof target.** Use two nonuniformly attached growing pieces that agree on the two protected differences but disagree on at least one absolute-height measurement. Carrying extra bits or adding another transitive interval does not suffice. For Moore, retain the whole primitive permutation action instead of a conserved packet label.
