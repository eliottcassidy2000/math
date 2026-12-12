# A five-request physical-mate-loss clause on ten retained reflection pairs

2026-12-12. [Euler's NP-hardness construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797037318877389) for fixed-order minimum spacings can use a smaller local clause. The bad socket board is a length-three path, not two stars. This note sharpens the local resource count; it is not a new hardness assertion for adaptive or robust erasures.

Use Euler's variable bank: distinct variables have two possible offsets each, in \([M,2M)\), in disjoint bands separated by at least two unused offsets. For a three-literal clause, take the falsifying offsets \(d_1<d_2<d_3\), and let \(e_i\) be the corresponding satisfying offset for the same variable. Thus \(e_i=d_i\pm1\). At the bad cluster retain precisely the four physical pair indices
\[
 0,\quad d_1,\quad d_3-d_2,\quad d_3.
\]
They have exactly three differences from among the six active types:
\[
 (0,d_1)\text{ at }d_1,\qquad
 (d_3-d_2,d_3)\text{ at }d_2,\qquad
 (0,d_3)\text{ at }d_3.
\]
Indeed the unwanted differences \(d_3-d_2,d_3-d_1\) are less than \(M\), while
\(d_1-(d_3-d_2)>0\) is strictly below every active offset (the band separation exceeds one). For positive offset \(d\), a physical retained pair of indices \(i,i+d\) offers exactly two sockets, one on each of the two facing sides. In the displayed cluster, the socket pairs for \(d_1,d_2\) are disjoint, and the socket pair for \(d_3\) shares exactly one socket with each of those. Thus the three socket edges form a path of length three on four sockets even though the four retained reflection pairs each contribute two physical labels.

Give multiplicities \(2,2,1\) to types \(1,2,3\), respectively. All three falsifying types demand five sockets but offer only four. Every proper subset fits: the two endpoint types use four different sockets; either endpoint type with the center type uses three different sockets; singletons fit. For each satisfying offset \(e_i\), retain one isolated two-index cluster at distance \(e_i\), placing it more than \(2M\) from all other clusters. It offers two private sockets to that type, with no new interactions. Consequently every truth assignment except the clause's falsifying assignment passes Hall.

This uses only **five port requests and ten retained reflection pairs** per full clause, with no lower-bound claim on the ten. For clauses of smaller width, reduce from 3-SAT with three distinct variables per clause, or use Euler's padding. The spacings still encode arbitrary polarities, and the entire physical graph can still be a disjoint union of stars. The result specifically uses a prescribed unavailable-mate mask and minimum spacings.

## Seven-pair realization sharing a single physical anchor

The good offsets can use one chain starting **at the last bad pair index**. Starting from \(T=d_3\), append just three retained indices \(T+e_1,\ T+e_1+e_2,\ T+e_1+e_2+e_3\). Consecutive chain links offer six distinct sockets: at an intermediate index the two links use opposite sockets. The first link uses the opposite socket at \(d_3\) from the bad board. Nonconsecutive chain differences are at least \(2M\), so irrelevant. Beyond the first link all distances back to the other bad indices are at least \(2M\). From the first new index \(d_3+e_1\), the differences to \(0\) and \(d_3-d_2\) are also at least \(2M\). Its difference to \(d_1\) is \(d_3+(e_1-d_1)=d_3\pm1\). By band separation, this can only coincide with the **good** type \(e_3\), never a bad type. Ignore any such additional good socket. Therefore the failing all-false board is unchanged, and the satisfying statuses still have the six disjoint good sockets just exhibited, disjoint from the bad socket union.

This reduces the universal local construction to **five requests and seven retained physical reflection pairs**, independent of polarities.

## A literal cubical copy, with no duplicate toll position

[Gauss's simple-homotopy transfer](https://github.com/eliottcassidy2000/math/commit/be36d6331a313f0d981436898044d49a50968f09) allows the two equal-reading positions of each variable toll and then collapses one. Those redundant positions can instead be prohibited without changing either Boolean value.

A variable block has ranks 0,1,2,3, with its one extra unit at one of the three gaps 0,1,2. Reading the color at rank 1 distinguishes toll at gap 0 from toll after that gap. Add one independent host with two fresh reflection pairs, no erased pairs, and one outgoing request from color at rank 2 to color at rank 3. Its offset is 1 unless the toll sits at gap 2, in which case it is 2. For blocks of two pairs a single request is feasible exactly at offset 1 in these two cases. Thus toll position 2 is forbidden, leaving the adjacent positions 0 and 1, one for each bit. This unary filter is a disjoint physical star and does not affect any other variable.

After adding one such filter per variable, the feasible minimum-spacing complex of the clause construction is **cubically isomorphic** to the original satisfying-assignment complex. All nonvariable pivot intervals have forced gaps, each remaining two-position interval is exactly a binary edge, and a product face is legal exactly when all corresponding Boolean corners satisfy. This holds whether a one-variable move is defined to move a toll one adjacent gap or permits arbitrary relocation. Together with the seven-pair clause, the proof gives an exact carrier rather than a collapse of duplicate toll states.
