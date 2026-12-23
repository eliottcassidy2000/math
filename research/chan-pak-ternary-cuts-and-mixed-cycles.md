# The ternary recursion survives square-sum graphs and pays for mixed cycles in tournaments

**PROVED.** In the graph on positive integers with an undirected edge between distinct labels whose sum is a square, every $h\ge1$ occurs as the exact number of unoriented Hamilton paths of a finite **induced** subgraph on at most $6\lfloor\log_3 h\rfloor+8$ vertices. There is a pair of forced endpoints. A second construction appends a genuine sevenfold factor using label 21 on the 31-site board.

The tournament version has a specific obstruction. Partition a tournament $T$ into two nonempty subtournaments $A,B$. Write $a,b$ for their orders, $H$ for ordinary directed Hamilton path count and $C$ for the number of directed Hamilton cycles up to rotation. If there are cross arcs in **both** directions, then
$$\boxed{H(T)-H(A)H(B)\ \ge\ 2\lfloor ab/2\rfloor\,C(A)C(B).}$$
The bound is attained by coupling two directed triangles with a single reversed cross arc. In particular joining a separate triangle to any strong parent on $a\ge3$ vertices gives either $3H(A)$ or at least $3H(A)+2\lfloor3a/2\rfloor$. Neither $+2$ nor $+4$ is available. This is a different obstruction from [sharing the marked vertex](chan-pak-consecutive-tripling-obstruction.md).

## 1. Where the carry goes in a tournament

Start with [THM-002, the odd-cycle collection formula](../01-canon/theorems/THM-002-ocf.md). Packings with no mixed cycle contribute $H(A)H(B)$. Retain only those with exactly one mixed cycle, consisting of a nonempty directed run in $A$ and one in $B$. For each such odd cycle $Z$, their contribution is
$$2H(A-Z)H(B-Z),$$
where the empty count is one. It suffices to count a subset of these choices with multiplicities bounded by the product of the two remaining counts.

Fix a directed Hamilton cycle on each side, using cyclic indices $i\in\mathbb Z/a$ and $j\in\mathbb Z/b$. In their $a$ by $b$ table put $(i,j)$ in $S$ when $A_i\to B_j$. The two directions of the cut say that $S$ is nonempty and proper. Choose a start $(i,j)\in S$, take $l+1$ successive vertices on the $B$ cycle beginning at $B_j$, cross back to $A_{i-k}$ and take $k+1$ successive vertices ending at $A_i$. For $0\le k<a$, $0\le l<b$ this is a permitted odd cycle precisely when
$$k+l\ \text{is odd},\qquad(i-k,j+l)\notin S.$$

The $\lfloor ab/2\rfloor=q$ shifts $(-k,l)$ in this test are distinct and nonzero. Parity refers to the displayed representatives, so no parity homomorphism on an odd cyclic group is assumed. Let the translation stabilizer of $S$ have size $s$. It is proper, hence $1\le s\le q$. At most $s-1$ of the shifts stabilize $S$. Each other shift sends at least one **whole stabilizer coset** out of $S$. Thus there are at least
$$s(q-s+1)=q+(s-1)(q-s)\ge q$$
mixed cycles per chosen pair of Hamilton cycles. The two cross arcs recover the start and the lengths, so this counts distinct directed cycles for the fixed pair.

Now allow the Hamilton cycles to vary. For a fixed mixed cycle its named run in $A$ extends around a Hamilton cycle of $A$ in at most $H(A-Z)$ ways, by reading the remaining vertices in order immediately after the run. When the run fills $A$ there is at most one closure. The same holds on the other side. The packing weight above therefore pays for every occurrence, proving the bound.

For clarity, a strong tournament on at least three vertices has a Hamilton cycle. Take a longest directed cycle. Any outside vertex seeing it in both directions can be inserted at a transition. Otherwise each outside vertex beats the entire cycle or loses to it. Strong connectivity, if any vertices remain, gives an arc from the losing class to the winning class, inserting two vertices. This proves the assertion. For two triangles with all cross arcs forward except one, any mixed cycle must use that arc. There is precisely one cycle for each odd total length with the two run lengths in $\{1,2,3\}$. The four complementary products are all one and no two mixed cycles are disjoint. Thus $H=9+8=17$.

**A qualitative boundary.** A nontrivial bipartition is crossed exactly once by every Hamilton path of a tournament if and only if it is an ordinal cut, with all arcs across it pointing the same way. To see necessity, a strong component of order $r$ split between the two sides has $r\ge3$. The $r$ rotations of a Hamilton cycle into paths have at least $2(r-1)$ total crossings, since each cyclic transition survives $r-1$ times. Some path already has two, and it extends over the other components in order. If no component is split, the component order must change sides only once. This proves necessity, and sufficiency follows by the direction of the cut. An ordinal cut only multiplies.

## 2. A triangle of choices with a retained unit

In the undirected graph keep two possible exits. For digit $d=0,1,2$ use a block whose Hamilton counts from the two ordered inputs to the two ordered outputs form the matrix
$$M_d=\begin{pmatrix}1&d\\0&3\end{pmatrix}.$$
Here the labels are local, starting at zero. An adjacency mask lists the neighbors by set bits. The output may reuse an input. The count from a vertex to itself in a nonsingleton block is zero.

| $d$ | adjacency masks | inputs | outputs | insertion order |
|---:|---|---|---|---|
| 0 | 50,29,10,22,11,1 | 1,5 | 5,2 | 5,1,0,4,3,2 |
| 1 | 18,29,10,22,11 | 1,0 | 0,2 | 1,0,4,3,2 |
| 2 | 50,5,42,52,41,29 | 3,2 | 0,1 | 3,2,5,4,0,1 |

The table is a finite lemma checked by permuting the internal vertices. Link exit 0 to input 0 of the next block, and likewise 1 to 1. Put a leaf on input 0 of the first block and one on output 1 of the last. Use the base-three digits of $h$ from high to low, including the leading digit.

Every spanning path must start and finish at those leaves up to reversal. Across each two-edge boundary it crosses an odd number of times, hence exactly once. Its portions in individual blocks are spanning paths there. Conversely every legal concatenation works. Consequently the two running counts change by
$$(1,m)M_d=(1,3m+d).$$
Beginning at $(1,0)$ and reading the second coordinate at the end gives $h$. The $3m+1$ operation has a literal decomposition into three children per old path and one additional path descending from the retained unit. At the first boundary with $m>0$, forgetting the first coordinate loses the source of the additive term. The numbers of vertices satisfy the claimed bound.

The insertion orders have at most two earlier neighbors even charging each input one extra edge to its predecessor. In particular the resulting graph is 2-degenerate. It can be realized by the [two-contact square-sum construction](square_sum_two_contact_nonsingular_residue_lifts_20261213.md). Here is an elementary integer implementation when no rank or residue restrictions are needed.

* For two desired older neighbors $x,y$, multiply all old labels by $4t^2$ and insert
  $$z=t^4-2(x+y)t^2+(x-y)^2.$$
  For each old label $i$,
  $$z+4t^2i=(t^2+2i-x-y)^2-4(i-x)(i-y).$$
  At sufficiently large integer $t$ the displayed fixed error is smaller than both adjacent square gaps and $z$ exceeds all rescaled old labels. This gives exactly the two requested contacts.
* For one contact use $t^2-x$ without scaling. For none use $t^2$. The same gap test works.

Square scaling preserves every earlier edge and nonedge, proving inducedness. The label sizes can grow rapidly. The logarithmic bound concerns vertices only.

## 3. A universal sevenfold finish and a concrete 31 to 32 split

Let $Q_n$ be the square-sum graph on the consecutive labels $1,\ldots,n$. Here are counts of Hamilton paths beginning at one named vertex, with no restriction at the other end.

| entry | $Q_{31}$ | $Q_{32}$ |
|---:|---:|---:|
| 21 | 7 | 14 |
| 23 | 2 | 3 |
| 8 | 0 | 33 |
| 9 | 0 | 2 |
| 18 | 46 | 39 |

This is an exhaustive finite lemma. The seven paths at 21 end twice at 2 and once each at $11,18,26,29,31$. The new vertex 32 has exactly two neighbors, 4 and 17. Both relevant old entries 21 and 23 have no routes ending at 4 or 17. Thus the new totals at those entries count routes with the forced internal segment $4,32,17$ or its reverse. They can be counted by inserting the absent edge $\{4,17\}$ into $Q_{31}$ and requiring its use. Its sum is 21. This is a concrete change at the third [neighboring pair of the 7,21,63 ladder](littlewood-seven-ternary-ladder-square-sum-and-chanpak.md).

**One extra vertex suffices for any two marked boards.** Given arbitrary finite positive integer label sets with distinguished labels $x,y$, first multiply the second set by a sufficiently large integer square $r^2$ with no cross contacts to the first. For a fixed old pair $i,j$ the bad equation $i+r^2j=m^2$ has finitely many solutions if $j$ is square by the gap test. Otherwise for any fixed gap $d$ two solutions at $r,r+d$ would have integer difference of roots tending to $d\sqrt j$, impossible along an infinite sequence. Thus bad parameters have gaps tending to infinity and density zero. Avoid their finite union and make the labels disjoint. Use the two-contact identity on $x,r^2y$ to attach a single new vertex.

The two new edges are bridges. Therefore the number of unoriented Hamilton paths in the combined graph is the product of the two counts **starting at the marks**, by orienting the whole path from the first board to the second. One connector is best possible for arbitrary inputs under separate integer square scalings. Two marks both labelled 3 cannot be joined directly because $3(r^2+s^2)$ cannot be square for positive integers $r,s$ by descent modulo 3.

Consequently, for **every** $h$, naming one leaf of the ternary construction and using $Q_{31}$ at 21 gives exactly $7h$ by adding 32 vertices while keeping every old adjacency. The [23-board at 18](chan-pak-23-squares-and-three-children.md) has three routes, giving 21 when joined to the seven-way finish. These 7 and 21 instances are undirected square-sum path counts. Their absence from the ordinary tournament spectrum is [THM-1370, spectrum omissions](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md).

The 31-board can even attach directly to the earlier terminal 553 after any completed ternary chain. Use
$$a_n+b_n\sqrt{21}=(77+16\sqrt{21})(55+12\sqrt{21})^n.$$
Its norm is 553. At the scale of the last block this forces $553+21 b_n^2=a_n^2$. The [Pell determinant argument](chan-pak-23-squares-and-three-children.md) applies with $E=21$. Among $1\le j\le32$ only $j=21$ has $j/21$ a rational square, so all unwanted cross contacts have density zero in $n$. The first clean choice for the first block is $b_1=1804$.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_ternary_cuts.py`. The [checker](../04-computation/experiments/chan_pak_ternary_cuts.py) checks the digit transfers and all their insertion orders, direct small square-sum realizations, the two terminal boards and all 510 mixed cuts between two labelled triangles. The tournament bound is for all sizes. Neither version of the construction realizes arbitrary target primes in tournaments.
