# A periodic syndrome rule for one-defect Gilbreath strip control

Consider the bounded strip with a height-\(M\) leftmost seed and a width-\(k\) binary suffix, all suffix initial bits arbitrary, and a selectable binary boundary input on the right. This is **one** large defect, not the whole box of integer states. [Kaczynski's control reduction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_gilbreath_pascal_covering_radius_control_20261212.md) says the worst-case forced number of decrements in \(T\) steps is the covering radius of the first \(k\) binary Pascal columns truncated to \(T\) rows.

Write \(T=k+r\) and let \(P\) be the least power of 2 at least \(r\ge1\). For fixed slack \(r\), the radius depends **only on \(k\bmod 2P\)**. Thus for long strips the small extra horizon beyond the suffix length can be tested with at most \(2P\) syndrome graphs of \(2^r\) vertices each, independent of the actual width.

Two exact consequences:

* If \(1\le r\le 2^{v_2(k)}\), the radius is exactly \(r\). In particular, when \(M-1\le2^{v_2(k)}\), the optimal one-defect forcing time is \(k+M-1\).
* At height \(M=3\), the optimal one-defect time at **every** suffix width \(k\ge1\) is \(k+2\) for even \(k\) and \(k+3\) for odd \(k\). This is strictly below the conjectural all-state time \(2(k+1)\) for \(k\ge2\). Thus single-defect adversaries, even with every possible binary suffix, cannot prove the [general-strip height-three lower bound](https://github.com/eliottcassidy2000/math/blob/58ba94b371b0551c164fb3b8d561a4bbc92e0b74/05-knowledge/results/hardy_gilbreath_boundary_control_and_modular_limit_20261212.md).

## The finite syndrome graph

The full Pascal matrix \(P_T\) modulo 2 is its own inverse, by the subset interpretation of Lucas's theorem. Therefore the parity check for the first \(k\) columns consists exactly of its rows indexed \(k,\ldots,k+r-1\). A bit error at column \(j\) gives a syndrome with a 1 at row \(i\) exactly when the set of bits of \(j\) is contained in that of \(i\). Its Hamming cost is 1. The covering radius is the largest distance from zero in this syndrome Cayley graph: repeated columns are irrelevant.

Cut these \(r\) row indices into blocks of length \(P\). They occupy at most two adjacent blocks. In one block, all high bits above the low \(\log_2 P\) bits are fixed. Any active column selects that high block and is a subset column on the low-bit row indices, independent of the common high part. With two blocks, write their high indices \(u,u+1\). A high-bit column can select both blocks or just the second. It can select just the first if and only if \(u\) is odd: when \(u\) is even its set of bits is contained in that of \(u+1\), and when \(u\) is odd its bottom bit disappears from \(u+1\). The two joint/exclusive possibilities follow by taking the empty high mask or a bit in the required set difference; the second block always has a fresh set bit. Any claimed nonzero column is an actual column, since its index is a subset of some selected row so is \(\le T-1\). The resulting set of column syndromes depends only on the start offset within a \(P\)-block and the parity of the high block index, proving the periodicity.

If \(k\) is divisible by a power of two at least \(r\), the low row indices are \(0,\ldots,r-1\) in one block. Nonzero columns are precisely those of the invertible \(r\times r\) Pascal matrix. The syndrome graph is then a hypercube in that basis, of radius \(r\). A shorter time cannot force \(r\) decrements because the syndrome dimension bounds its radius by the smaller slack.

## Height three and the role of carry

A height-3 seed requires two decrements. Times up to \(k+1\) cannot force two. At \(T=k+2\), if \(k\) is even the two syndrome rows are nested, so one nonzero syndrome is missing as a column and the radius is 2. If \(k\) is odd, the columns \(j=k,k+1,0\) give the three nonzero syndromes \(10,01,11\); the radius is 1. At \(T=k+3\) for odd \(k\), rows \(k+1,k+2\) are nested, so again a syndrome is missing. But there are at least four distinct nonzero columns, given by \(j=k+2,k+1,k,0\) respectively. Add zero to this column set. Any translate of a set of more than four elements of \(\mathbf F_2^3\) intersects the set, so every syndrome is the sum of two such columns. The radius is exactly 2. This proves the two stopping times without a width cutoff.

The periodicity was independently checked in 960 exact syndrome BFS cases, for \(1\le r\le10,\ 1\le k\le96\). This is a control benchmark for a binary boundary, not a claim that the actual prime triangle supplies the chosen input or contains only one large defect.
