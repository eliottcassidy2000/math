# Two path tilings of a square and a positive formula for every star count

**PROVED.** Every labelled binary square gives two path tilings and a
word on their common path. It also has a second realization inside a
tournament, where its permanent counts maximum possible returns after
a factorial normalization. For a tournament exterior, all the star
counts of [the level-11 construction](torus-eleven-wedge.md#5-exactly-one-pair-of-heights-survives-a-return-with-gain-two)
are positive sums of such normalized readings, allowing zero summands.
In the signed gain the first negative coefficient occurs exactly at
the two-return minors. No spectral coverage claim follows.

## One square, two labelled tilings

Here $A_{ij}=1$ means $i\to j$ (source row first). For an $n\times n$
square use the path $0\to1\to\cdots\to n$ on both pages. Mark edge
$e_i=(i,i+1)$ by the bit $A_{ii}$, without changing its direction.
For $0\le i<j<n$ put the following bits on the chord $(i,j+1)$, with
one denoting forward orientation.
$$
 T^+_{i,j+1}=A_{ij},\qquad T^-_{i,j+1}=1-A_{ji}.
$$
This is a bijection with an ordered pair of tilings and $n$ marks.
The two pages have $\binom n2$ free bits apiece and can coincide.
Keep the actual marked paths when passing to the
[THM-1430 tiling and metagraph dictionary](../01-canon/theorems/THM-1430-the-tiling-class-metagraph-dictionary-and-which-tricks-pay.md).
Its isomorphism-class quotient can identify distinct tilings.

| $(A_{ij},A_{ji})$ | page bits | pair |
|---|---|---|
| 00 | 01 | absent |
| 10 | 11 | $i\to j$ |
| 01 | 00 | $j\to i$ |
| 11 | 10 | mutual |

Thus a ternary entry $A_{ij}+A_{ji}\in\{0,1,2\}$ retains the pair
type. Every entry of type one needs its own direction bit. At three
vertices the transitive and cyclic tournaments have the same types
and Hamilton counts 1 and 3. A tournament means equal pages and all
marks zero. Its diagonal is irreflexive, and its orientation need not
be transitive. Interchanging pages keeps the one-way arcs and exchanges
absent with mutual pairs. Even at two vertices the latter operation
can change the count from zero to two.

A principal deletion of $i$ contracts $e_i$ on both pages. The merged
vertex inherits comparisons to its left from $i$ and to its right
from $i+1$. Repeated contractions commute since the surviving blocks
take the comparison between their facing endpoints. This recovers
precisely the tilings for every principal submatrix.

A directed step $i\to j$ of $A$ uses $i\to j+1$ in $T^+$ on ascent
and $i+1\to j$ in $T^-$ on descent. At a peak or valley the chords meet
and the page changes. At a monotone middle vertex $j$ they use opposite
ends of $e_j$, requiring a backward traversal on ascent and a forward
one on descent. Thus a path visits edge labels, with specified page
changes and rail traversals. It need not be a directed path on either
page. Loops do not affect ordinary Hamilton paths.

## The top star count realizes a permanent

Let an exterior $W=X\sqcup Y$ see a module in the directions
$X\to *\to Y$. In an allowable order insert $r$ identical stars,
never adjacent, and require all successive arrows to exist. Denote
the number by $s_r$, including $s_0=H(A)$ for the exterior adjacency
matrix $A$. On deleting the stars, let an exterior order $\pi$ have
$q$ transitions $Y\to X$ and $j$ absent transitions from $X$ to $Y$.
Discard any order with a missing step of another type. Virtual initial
$X$ and final $Y$ give $q+1$ possible star positions, of which $j$
are mandatory. Thus
$$
 \sum_{r\ge0}s_r t^r=\sum_\pi t^j(1+t)^{q+1-j}.
$$

If both shores individually are tournaments, the degree is $\nu+1$,
where $\nu$ is the matching number of the actual arcs $Y\to X$.
Indeed those $q$ transitions are disjoint. Conversely choose $k$
disjoint returns $y_i\to x_i$ and any ordering of them. Use
$$
 P_X * y_1 x_1 * \cdots * y_k x_k * P_Y ,
$$
where the two end paths cover the unmatched vertices of their shores.
They exist by Rédei, with the empty path allowed. This realizes every
$k\le\nu$.

For any binary $n\times n$ matrix $B$, take two disjoint shores of
size $n$, arbitrary tournaments within them, and $y_i\to x_j$ iff
$B_{ij}=1$, reversing all other cross pairs. This is a genuine
tournament exterior even when $B$ has loops or defects. Diagonal
positions now join different vertices. At $n+1$ stars only the displayed
order with empty end paths is possible. Hence
$$
                 s_{n+1}=n!\operatorname{per} B .
$$
Modulo two the normalized count equals $\det B$. The normalization
must precede the reduction.

This reading uses ordinary tournament Hamilton counts alone if exact
integer linear combinations and divisions are allowed. Replace the
star module by a transitive set of size $j$ and call the count $h_j$.
Filling $r$ nonempty ordered runs is a surjection onto the slots,
with each internal order forced. Thus
$h_j=\sum_r r!\,{j\brace r}s_r$ with Stirling numbers of the second kind.
Writing $c_j=[u^j]u(u-1)\cdots(u-n)$ gives
$$
           \sum_{j=1}^{n+1}c_j h_j = (n+1)!n!\operatorname{per}B
$$
by expanding powers in falling factorials. This is an extraction from
several tournaments. It does not realize the quotient as one count.

## All star counts by square minors

Write $J$ for the all-ones matrix. For **any** binary square $A$ on $W$,
$$
 H(A)=\sum_{S\subseteq W}\det((J-A)[W\setminus S])\operatorname{per}(A[S]).
 \tag{1}
$$
Empty determinants, permanents and path counts are one. To see this,
use $Z=\operatorname{diag}(z_i)$ with commuting $z_i^2=0$. By the
[earlier squarefree path identity](../05-knowledge/results/binary_matrix_hamilton_inverse_36_20261130/README.md)
the full coefficient in $\det(I+Z(J-A))/\det(I-ZA)$ is $H(A)$.
Indeed the ratio is $1+\mathbf1^\top(I-ZA)^{-1}Z\mathbf1$, where
repeated visits vanish. In the reciprocal denominator
$\exp(\sum_{k\ge1}\operatorname{tr}((ZA)^k)/k)$ the trace counts
oriented cycles with their $k$ possible starts. Exponentiating counts
unordered sets of vertex-disjoint cycles, including loops. This gives
the permanent coefficients. Multiplication with the principal minors
in the numerator proves (1).

Let $C_r$ adjoin $r$ labelled copies of the star, without any arrows
among them. Put $d(U)=\det((J-A)[U])$ and
$e(U)=\det((J-C_1)[U\cup\{*\}])$. For $S\subseteq W$ define
$$
 P_j(S)=\sum_{\substack{I\subseteq S\cap X,\ L\subseteq S\cap Y\\ |I|=|L|=j}}
              \operatorname{per} A[S\setminus I,S\setminus L].
$$
Rows and columns can have different names but must have the same size.
Then for $r\ge1$ and $U=W\setminus S$,
$$
 \boxed{s_r=\sum_{S\subseteq W}
       \left(r!\,d(U)P_r(S)+(r-1)!\,e(U)P_{r-1}(S)\right).}        \tag{2}
$$
Apply (1) to $H(C_r)=r!s_r$. The star rows of $J-C_r$ are identical,
so either zero or one of them can occur in a contributing determinant.
With $j$ stars on the permanent side its value is $(j!)^2P_j(S)$,
since one independently assigns their incoming and outgoing edges.
There are $r$ choices if one star goes to the determinant. Division gives
(2), including $(r-1)!\mid s_r$. One can also see the divisibility by
permuting the nonempty intervals between stars.

For a tournament exterior $J-A=I+A^\top$ and $2I+A+A^\top=I+J$
is positive definite. Thus all principal minors of $I+A$ are strictly
positive, by positive real parts of eigenvalues and conjugate pairing.
The same holds with one star. This proves positivity in (1) and (2).
For a general exterior use the ternary correction
$J-A=I+A^\top-E$, where $E=A+A^\top-(J-I)$ has off-diagonal entries
$-1,0,1$ and diagonal $2A_{ii}$. Positivity can fail. With only the
mutual pair $0\leftrightarrow2$ among three vertices, $\det(J-A)=-1$
and $H(A)=0$.

## The two-return threshold for the signed gain

For a tournament exterior let $D=I+A[U]$, let $x$ indicate $X\cap U$
and set $v=D^{-1}x$, $\sigma=\mathbf1^\top v$. The Schur complement
of $D$ after adding the star gives
$$
 \frac{e(U)}{d(U)}=1-(\mathbf1-x)^\top v
     =\frac{1+\|v\|^2+(\sigma-1)^2}{2}>\frac12.
$$
Indeed $x^\top v=(\sigma^2+\|v\|^2)/2$. For a single shore $U$,
including the empty set, $e(U)=d(U)$ by triangularity.

For the exceptional module pair of [the returning step](torus-eleven-wedge.md#5-exactly-one-pair-of-heights-survives-a-return-with-gain-two),
half the signed gain up to the fixed order of the pair is
$L=s_1+60s_2-300s_3-720s_4-360s_5$. Put
$(b_0,\ldots,b_6)=(0,1,60,-300,-720,-360,0)$. Equation (2) gives
$$
 L=\sum_{S\subseteq W}\sum_{j=0}^5 j!
      \left(b_jd(U)+b_{j+1}e(U)\right)P_j(S).
$$
For $j=0,1$ the coefficients are positive. At $j=2$ the coefficient
is $120d(U)-600e(U)<-180d(U)$. All later coefficients are negative.
Write $L=P-N$ with these two groups taken positively.
Then $N>0$ precisely when $\nu\ge2$. Indeed each permutation
contributing to $P_j(S)$ needs at least $j$ disjoint returns, by
counting columns from $X$ against the available rows from $X$.
Conversely two disjoint returns give a term of $P_2$ on their four
endpoints. If $\nu=1$, the original positive $s_1+60s_2$ already
excludes $|L|=1$.

When $k=\min(|X|,|Y|)\ge1$, $P_k(S)$ forces $U$ into one shore.
Thus $s_k\ge s_{k+1}$ by (2). In particular at $k=2$ we obtain
$N=240s_3$ and $P=s_1+60(s_2-s_3)$. The two previously constructed
examples admit the following exact positive decompositions.

| exterior size | $(s_1,s_2,s_3)$ | $P$ | $N$ | $L$ |
|---:|---|---:|---:|---:|
| 7 | $(361,294,60)$ | 14401 | 14400 | 1 |
| 8 | $(779,637,130)$ | 31199 | 31200 | $-1$ |

The remaining construction problem is to vary $P,N$ together while
retaining their unit separation and controlling the actual common
height. The identity alone does not prescribe that height.

**FINITE-EXACT.** Run the [standard-library checker](../04-computation/experiments/torus_star_minors.py)
from the root with `python3 -B 04-computation/experiments/torus_star_minors.py`.
The [output](../04-computation/experiments/torus_star_minors.txt)
also agrees under `python3 -B -O`. It tests every binary square through
order three, all shore cuts on tournaments through four, both larger
examples and a negative complement minor. Direct star insertion and
ordinary Hamilton path recursion are separate from the determinant
and permanent calculation. The SHA-256 digests of source and output are
`c83fa75775830e896f66913cda8c8854a95c3fdac4f9cbce0e73173b45d04d1d`
and `c63bf2705d5b2df17c10af2c5f5fac8f15a40f0952465df544fef46029a3a70a`.
