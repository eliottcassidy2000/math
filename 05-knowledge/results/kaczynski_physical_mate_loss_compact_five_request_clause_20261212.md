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
