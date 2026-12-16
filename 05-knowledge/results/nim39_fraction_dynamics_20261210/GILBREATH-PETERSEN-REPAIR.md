# A Petersen graph repairs the next digit on ten named prime labels

**PROVED for odd labels with known residues modulo four.** On any ten successive labels, fifteen paired product comparisons suffice to recover **all nine half-gaps modulo four**, even with one arbitrary wrong comparison or two erasures. Fifteen is the minimum in the model of independent pair readings on arbitrary odd labels with these residues. The Petersen graph attains it. The same graph works at every finer binary precision for the *relative* lift. The comparison count treats a pair of product outputs as one symbol, with corruption charged per symbol.

## What the two products remember

On an edge $ij$ use any third label $w$ and divide the $(1,5,5)$ product on $x_i,x_j,w$ by the $(5,1,5)$ product in the same order. Both give the ordinary product modulo 40. Retain the ratio
$$
                     (x_j/x_i)^4\bmod 2^m .
$$
For $m\ge4$, on each prescribed class of odd $z\bmod4$ the fourth power is a bijection from lifts modulo $2^{m-2}$ to the residues $1\bmod16$ modulo $2^m$. Indeed
$$
       v_2(z^4-z'^4)=v_2(z-z')+2
$$
for distinct $z,z'$ in the class, since $z+z'$ and $z^2+z'^2$ each contribute one. The domain and codomain both have $2^{m-4}$ elements. This corrects the increment in the [original source calculation](GILBREATH-TWIN-PATH.md). Its moduli 32 and 64 are unchanged.

At $m=5$ write $x_i=a_i+4t_i\bmod8$, with the known $a_i$ equal to 1 or 3. Normalizing out $(a_j/a_i)^4$ leaves
$$
                           1+16(t_i\oplus t_j)\pmod {32}.
$$
This follows by expanding the two fourth powers. Thus the named comparison reads an edge XOR, and
$$
       (x_{i+1}-x_i)/2\equiv(a_{i+1}-a_i)/2+2(t_i\oplus t_{i+1})\pmod4 .
$$
Every bit string occurs on arbitrary increasing odd labels by spacing representatives sufficiently far apart. Prime realizability of every string is unnecessary and is not asserted.

At general $m$, two vectors of vertex lifts agree on an edge precisely when $x'_i/x_i=x'_j/x_j\bmod 2^{m-2}$. On a connected graph the missing coordinate is a single common multiplier $1\bmod4$. One known vertex removes it. Without the anchor, multiplying the labels by 5 preserves every comparison, and can change the next bit of a half-gap. Even gaps still have invariant residue modulo eight at $m=6$. More generally the invariant precision on a gap $g$ is at least $\min(m-3,2+v_2(g))$ bits.

## Distance equals edge connectivity

For two distinct relative lifts the vertex multipliers partition the vertices into at least two classes. Disagreements are exactly the edges across classes. Their minimum count is the edge connectivity for every $m\ge5$ since a binary split across a minimum cut attains equality. Thus at $m=5$ obtaining all consecutive differences with one wrong edge requires minimum degree at least three, hence at least $\lceil3n/2\rceil$ comparisons. This is a Hamming distance argument. The [affine cut rank of a quadratic report](DECIMAL-MERGES.md) concerns the memory needed to merge subtrees, a different resource.

Take the ten two-subsets of five points, with an edge for disjointness. This cubic Petersen graph has no triangles and two vertices have at most one common neighbor, so there are no four-cycles. A smaller side of a cut has size $r\le5$. For $r<5$ it induces a forest with at most $r-1$ edges. For $r=5$ it has at most five edges since a pentagon cannot have a chord. Thus at least three edges leave the side, with equality on a singleton. There are fifteen edges, meeting the lower bound. To include an eleventh vertex, subdivide one edge and link the new vertex to a third old vertex. Any cut splitting old vertices retains at least the old cut size. The new singleton costs three. This gives the optimal seventeen comparisons.

## Actual prime windows

**FINITE-EXACT.** Use the [2 and 42 exchange](GILBREATH-DECIMAL-PRODUCT.md) and [two windows with the same four unit payments](GILBREATH-TWIN-PATH.md). Label the Petersen vertices by the two-subsets in lexicographic order, from index zero. Subdivide edge $(0,7)$ and link to 1 in the eleven-vertex case. In the table the string records which of the vertex bits changed, before taking edge differences.

| Window | Graph | Bit change | Changed edges | Minimum distance |
|---|---|---|---:|---:|
| Raw 2 versus 42 | $K_5$ | 10001 | 6 of 10 | 4 |
| First ten vertices of the payment twins | Petersen | 0110011101 | 8 of 15 | 3 |
| Full payment twins | Extended Petersen | 01100111010 | 9 of 17 | 3 |

Run **python3 -B gilbreath_petersen_repair.py** here. The [checker](gilbreath_petersen_repair.py) computes the product ratios, exhausts every binary cut modulo complement including the one-error spheres, and tests the lift bijections through $m=15$.

On the second pair the named source half-gap changes from 6 to 8, which the repaired bits detect. On the first pair the shared source 36 stays fixed while the neighboring payments move. A source reading alone loses that exchange. At a first failure through prime endpoint $10^{16}$ the [stride-four theorem](GILBREATH-STRIDE-FOUR.md) imposes a further consequence. A prescribed source read as $6\bmod8$ would have to be at least 14. If its actual terminal half-height were two it would have to pay at least twelve units along that winner. Neither the comparison graph nor the finite bound supplies the required payments on arbitrary larger prime inputs.

## Exactly two bad readings and the cost of resolving a tie

**PROVED.** The [simultaneous work on Petersen torsion lists](../../../research/petersen-torsion-code-two-error-list-and-weight-hierarchy.md) asks about errors in whole named stars on a different code. Ask its radius-two question here for individual paired product ratios. Fix $m\ge5$ and normalize by any choice of representatives of the known phases. The alphabet is the group of units $1\bmod4$ modulo $2^{m-2}$, of size $q=2^{m-4}$, by the fourth-power bijection. Edge symbols are endpoint quotients. There are $q^9$ relative vertex assignments. For received words in this alphabet the maximum number of assignments within two bad readings is **three**, at every precision.

| Number of candidates | Number of received words divided by $q^9$ |
|---|---:|
| Three, one candidate at distance one | $15(q-1)$ |
| Three, all at distance two | $10(q-1)(q-2)$ |
| Two | $30(q-1)$ |
| One | $1+15(q-1)+105(q-1)^2-3(15+10(q-2))(q-1)-60(q-1)$ |

Normalize a candidate to the identity. Every competitor differs on at most four edges. A partition into three or more multiplier classes would cost at least $\lceil3\cdot3/2\rceil=5$ edges by connectivity. The small-cut proof above leaves just singleton stars of size three and cuts around adjacent pairs of size four.

* One error on edge $uv$ gives the two other candidates obtained by changing just $u$ or just $v$ to fit that edge. Distance three makes the nearest candidate unique.
* With errors on two edges, a competing star must contain both and match at least one. A competing four-cut must contain and match both. For adjacent errors read both in the orientation pointing out of their common vertex $u$. If the symbols coincide, changing $u$ to fit both leaves one error, the preceding case. If they differ, changing $u$ in either of two ways fits one. No pair cut fits the unequal readings. The two other endpoints are nonadjacent, so any such cut covering both has $u$ inside and both opposite endpoints outside, forcing equality. In this second kind of three-way tie all candidates differ only at $u$, with the three incident reports asking for three different values. There are $10\binom32(q-1)(q-2)$ such error patterns per candidate, counted three times.
* Two disjoint errors can be covered only by a four-cut. The two inside vertices must be joined by a third edge between the two erroneous edges. There is at most one such connector by girth five. Choose the connector in 15 ways and one of the two remaining edges at each end. Exactly $q-1$ coherent nonidentity pairs work for that cut. Divide by two for the two candidates.

The last row follows by counting all incidences with radius-two balls. One trusted new edge query distinguishes a two-way tie, or three different values at one vertex. In the distance-one case a query can see at most two answers among the three candidates. An edge avoiding $u,v$ sees no change, an edge meeting only one detects just one change, and $uv$ agrees between the two alternatives. Two trusted queries from $u,v$ to a third vertex are necessary and sufficient in the worst case.

The same [checker](gilbreath_petersen_repair.py) enumerates all weight-at-most-two errors for $q=2,4,8,16,32$, quotienting by vertex assignments along a spanning tree. The six remaining chord readings classify the cosets. It uses additive coordinates since 5 generates the alphabet by $v_2(5^{2^j}-1)=j+2$, inductively by squaring. In particular the second type of triple first occurs at modulus 64. These counts concern the full lift alphabet before imposing primality.
