# A six-flip Pollock repair at the Fibonacci split prime 101921

**FINITE-EXACT.** The Fibonacci test gives a split prime \(p=101921\), outside the previous \(e=1\) donor class \(36\bmod49\) and the previous exponential family \(153\bmod160\). Five genuine labelled tournament stages realize all the following path counts and Pollock row indices. Each row index is one plus the outdegree at that fixed marked vertex, and its summand is \(F(j)=\binom{j+1}{3}\). At each listed endpoint \(H=2\sum F(j)+1\).

| Spanning path count | Five marked row indices | Host size |
|---:|---|---:|
| 101919 | 2,3,21,28,65 | 81 |
| 101921 | 2,4,34,49,53 | 81 |
| 713433 | 2,33,80,81,102 | 115 |
| 713435 | 3,52,57,91,102 | 115 |
| 713447 | 4,52,57,91,102 | 115 |

There are five fixed marked labels on each host. In the upper host the marked core site is 10. Its pentagon counts at the three endpoints are respectively 61, 53 and 54. The last step reverses exactly six physical arcs, initially oriented \((10,9),(14,10),(14,13),(15,13),(15,14),(22,16)\). The first five are in the right component of the core. The last reverses an adjacent pair in the transitive suffix, sending one row from \(F(3)=4\) to \(F(4)=10\) and leaving the other four row indices unchanged. These are endpoint identities.

**PROVED response for an arbitrary left tournament.** Write \((h,R,e)\) for the [one-return-arc rooted join profile](../../../01-canon/theorems/THM-4866-single-cycle-floor-bottom-band-uniquely-hamiltonian-one-arc-lorentzian-joins-and-crevasses.md), and \(d\) for the left root outdegree inside the left factor. The three right duals at \(p,7p-12,7p\) have profiles \((17,112,0),(425,612,66),(415,617,53)\). Pairing each with the same left via \(h h_B+R R_B-e e_B\) gives the following exact requirements:
\[
 p=17h+112R,\qquad 296h-167R-53e=0,\qquad -10h+5R+13e=12.
\]
The latter two equations impose the septuple endpoint and its final twelve-path step. Solving the two integer equations gives
\[
 (h,R,e)=(481,837,49)+t(953,1659,95).
\]
A tournament has odd \(h\) and nonnegative \(e\), forcing \(t\) to be even and nonnegative. Thus the same three right factors can meet these height conditions only at \(p=101921+404018k\) for \(k\ge0\). Conversely every actual left realizing the stated profile gives the three heights. The explicit left board for \(k=0\) has eight vertices and \(d=4\). Existence further along this profile ray is open.

The marked site in the right block has equal outdegree on both upper cores, independently of the left factor. It lies on 35 and 42 internal directed pentagons, respectively. In the right dual, paths beginning at the root and containing that site number \((0,2,10)\) and \((0,1,8)\) at lengths measured in vertices \((2,3,4)\). Each mixed pentagon uses the unique return arc. Its left segment is a simple rooted left path. A segment of one vertex has one choice; two vertices have \(d\) choices; the three-vertex counts multiply zero on both sides. The total change in pentagons through the chosen site is therefore \(42-35+8-10+(1-2)d=5-d\). The unit gain holds exactly at \(d=4\). A transitive appended suffix creates no cycles.

The two earlier stages at \(p-2\) and \(7p-14\) use other left factors. The discovery search paired rooted profiles on at most nine sites through the join dot product, relabelled upper right vertices while fixing the return root, and selected marked row ranks in a transitive suffix. The positive certificates require neither search completeness nor a global optimality assertion. Run [example101921.py](example101921.py) with \(\texttt{python3 -B example101921.py}\). It independently counts every spanning path on each of the five literal 16-site cores, verifies the marks and six flips in the enlarged hosts, and enumerates the marked cycles and right path responses.
