# A Sidon construction forces arbitrarily long staircase moves

Extends [Littlewood's seven-vertex eight-cell obstruction](https://github.com/eliottcassidy2000/math/blob/9e55e3965be187c6991a94b2daa81873671ce3b3/05-knowledge/results/littlewood_archive_staircase_tomography_and_entropy_20261211.md) from one isolated fiber to arbitrarily large support. In the marked Hamilton-path staircase, cell (a,b) controls a non-path tournament arc, and the three recorded margins are indexed by a, b, and a+b. We work with binary cells.

**Theorem.** For every m≥3 there is a staircase three-margin fiber with precisely two binary boards differing in 2m cells. It fits on a marked tournament with fewer than 8m²+3 vertices, and persists at all larger widths. In particular, the maximum size needed of a legal move is at least a constant times √n on n vertices. No finite family of bounded-size moves, even allowing all translations and placements, connects every binary fiber at all widths. This is a lower bound, not a claim about the sharp growth rate or minimal board size.

## Hide an entire matching cycle behind the third view

Choose distinct nonnegative integers b_0,…,b_(m−1) with distinct unordered two-term sums, allowing repetitions in the pairs. Index cyclically and set
```
C = max_i (b_i+b_(i+1)),
a_i = C−b_i−b_(i+1).
```
The a_i are distinct and nonnegative because the cyclic neighbor pairs are distinct (m≥3). Prescribe one entry in each row a_i, one in each column b_i, and one on each diagonal C−b_i, with zero in every other recorded margin. An eligible cell at row a_i and column b_j must satisfy a_i+b_j=C−b_l for some l. Equivalently
```
b_j+b_l = b_i+b_(i+1).
```
The unique-sum property forces {j,l}={i,i+1}, so the eligible row–column graph has exactly the edges (a_i,b_i) and (a_i,b_(i+1)). This is a single even cycle of length 2m. Its only perfect matchings choose all first edges or all second edges; each matching uses every diagonal once. Both are legal and there is no third board in the fiber. A legal path between them must therefore include their entire 2m-cell change as one step.

All eligible cells fit inside the triangle a+b≤C, since their sums are C−b_i. Other cells need not fit; the zero margins already forbid them. Thus the board needs only n=C+3 tournament vertices under the marked-path convention.

## Quadratic size and a five-clock example

Choose a prime p with m≤p<2m and b_i=2p i+(i² mod p), i=0,…,m−1. If two unordered pair sums coincide, comparison of the low remainders (whose sum is <2p) forces the sums of the indices to coincide. The square sums are equal modulo p, hence the products of the indices are equal modulo p (p odd). The two unordered pairs are the root multisets of the same quadratic over F_p, and the indices already lie between 0 and p−1. This proves the required property and b_i<4m², giving C<8m². The use of a prime in this range is just Bertrand's postulate; an entirely elementary cubic-size substitute is b_i=2m²i+i².

For m=5 one can use the compact cyclic list (11,0,9,4,1). Its unsorted set {0,1,4,9,11} has ten distinct positive differences (1 through 11 except 6); distinct positive differences imply uniqueness of unordered pair sums. Here C=13, rows are (2,4,0,8,1), and diagonals are (2,13,4,9,12). The two boards in this 16-vertex marked staircase require a ten-cell move. It is a literal 5-cycle in the assignment between rows and columns, not a statement about five-cycle moves in the unrestricted tournament metagraph.

The row–column matching replay for the quadratic templates at m=3,…,15 and for the compact five-clock example found exactly two perfect matchings in every case. The proof explains why the linear six-cell hexagon basis and the binary legal edit problem diverge: the third-view zero diagonals can force the support graph to lose every shortcut.
