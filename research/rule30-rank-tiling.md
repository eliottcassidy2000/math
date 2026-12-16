# Recovering the Rule 30 effective rank from one staircase metagraph node

**PROVED reduction.** The signed binary cut of the center column can
be encoded as a staircase Young diagram tiling so that **one
isomorphism class, even merged with its converse, determines the
effective rank exactly**. No row or column marks survive at the node.
Rank divergence is equivalent to either of two conditions on these
nodes, a diamond density tending to \(1/4\), or distance from the
transitive node asymptotic to half the number of arcs. Establishing
either condition for the infinite single-seed center remains **OPEN**.

## A tournament with two vertices per row and column

Use the [binary cuts](rule30-crossing-moments.md) of the time-zero
single-seed center \(c\). For \(R=2^k,C=2^{m-1-k}\), take
\(A_{ij}=(-1)^{c(RC+i+Rj)}\), \(0\le i<R,\ 0\le j<C\).
Repeat every row or every column of the shorter dimension equally
to make a square matrix \(A\) of order \(d=\max(R,C)\). Repetition
by a factor \(b\) multiplies every nonzero squared singular value
by \(b\), so the original effective rank is
\[
          D=d^4/G,\qquad G=\operatorname{tr}((AA^\top)^2).
\]
The construction works on every square sign matrix of dyadic order.

Write \(H=H_d\) for the skew dominance matrix obtained from
\(H_1=[0]\) by [THM-447, skew-Sylvester doubling](../01-canon/theorems/THM-447-skew-sylvester-doubling.md):
\[
 H_{2d}=\begin{pmatrix}H&H+I\\ H-I&-H\end{pmatrix},
 \qquad H_d^2=-(d-1)I.
\]
The square follows by block multiplication. Put
\[
 P=I_d\otimes\binom11,\quad
 L=H\otimes\begin{pmatrix}1&-1\\-1&1\end{pmatrix}
       +I_d\otimes\begin{pmatrix}0&1\\-1&0\end{pmatrix},\quad
 B=PAP^\top,\quad
 S=\begin{pmatrix}L&B\\-B^\top&L\end{pmatrix}.
\]
The \(n=4d\) vertices come in pairs. Each cross-comparison is the
actual sign of its cut cell, repeated over its four representative
pairs. The internal comparisons make the two members of each pair
oppose each other against all other pairs on their side. There are
no ties. A positive entry means the row vertex beats the column vertex.

Switch signs by diagonal conjugation along the chosen vertex order
to make every consecutive arc forward. Explicitly \(e_0=1\),
\(e_{i+1}=e_i S_{i,i+1}\). This is the
[THM-474 path gauge](../01-canon/theorems/THM-474-tilings-are-switching-classes.md).
The remaining \(\binom{n-1}2\) arcs fill the staircase
\(\delta_{n-2}\), labelled by nonconsecutive pairs, with 1 for
a backward arc. Map this tiling to its tournament isomorphism class
merged with its converse as in [THM-781, Hamiltonian-path fibres](../01-canon/theorems/THM-781-hamiltonian-path-inverse-metagraph-fibre.md).
Different gauges can give different nodes. The formula below holds
on every resulting node.

## What survives forgetting the marks

Write \(F=\operatorname{tr}(S^4)=\|S^2\|_F^2\). In pair sum and
difference coordinates, \(L=\left(\begin{smallmatrix}0&-I\\I&2H\end{smallmatrix}\right)\).
Thus \(\operatorname{tr}L^4=16d^3-16d^2+2d\),
\(P^\top LP=0\) and \(P^\top L^\top LP=P^\top P=2I\).
Squaring \(S\), the two diagonal blocks are \(L^2-BB^\top\) and
\(L^2-B^\top B\), and the top right is \(LB+BL\).
The mixed inner product \(\langle LB,BL\rangle\) vanishes by
\(P^\top LP=0\). Since \(\|LB\|_F^2=\|BL\|_F^2=4d^2\)
and \(\operatorname{tr}((BB^\top)^2)=16G\), we obtain
\[
                         F=32d^3+4d+32G.                           \tag{1}
\]

A diamond consists of a directed triangle and a fourth vertex beating
all three or losing to all three. Its count \(J\) satisfies
\[
 32J=\tfrac12 n^2(n-1)^2-4\binom n4-F.
\]
Indeed each principal four-minor is 9 for a diamond and 1 otherwise,
by squaring the three-term Pfaffian on the four tournament types.
Their sum is \((\operatorname{tr} S^2)^2/8-F/4\) by Newton's
identities. See also [Belkouche, Boussaïri, Lakhlifi and Zaidi,
Proposition 3](https://arxiv.org/pdf/1906.04672#page=4).
Both \(F\) and \(J\) survive switching, relabelling and converse.
Consequently
\[
 \boxed{\displaystyle J=\frac{8d^4-2d^2}{3}-d^3-G.}                 \tag{2}
\]
Equivalently the excess over the all-positive cut is eight times
the number of \(2\times2\) rectangles of negative sign product.
Expanding \(G\), each such rectangle contributes four ordered terms
that each fall by two. This explains how the individual rectangle
parities enter a statistic on an unmarked class.

The internal comparisons matter. A naive cut on four vertices with
two ordered rows and two ordered columns, all row-to-column signs
positive, yields the transitive class. Reverse just the comparison
of the second row with the first column. The class is still transitive
by swapping those two in the order. The cut effective rank has changed
from 1 to 2. The double representation avoids that loss.

## An equivalent distance in the metagraph

Use the graph on converse-merged classes joined by **one tile flip**
in some presentation, distinguished from the complementary-tiling
lines of [THM-787](../01-canon/theorems/THM-787-transitivity-flow-on-the-metagraph.md).
Let \(f\) be distance to the transitive class. Then \(f\) equals
the minimum number of backward arcs over vertex orders. This minimum
is a class invariant changing by at most one in a single flip.
An optimal order has all consecutive arcs forward, since swapping a
backward consecutive pair improves it. It therefore realizes a tiling
whose backward arcs can be flipped one by one to the transitive node.

Put \(K=\binom n2-2f\), the maximum forward-minus-backward count.
For any tournament,
\[
                  F\le4n^2 K,\qquad K\le n F^{1/4}.               \tag{3}
\]
For the first inequality take signs \(x_i,y_i\). Sort vertices into
the four groups \((x_i,y_i)=(+,+),(-,+),(-,-),(+,-)\) in that
cyclic order. A random cyclic rotation, with uniform orders inside
groups, has expected advantage \(x^\top S y/4\). Indeed opposite
groups cancel and adjacent pairs have mean order sign \(1/2\) in
the cyclic direction. Thus \(|x^\top S y|\le4K\), also for weights
in \([-1,1]\) by independent averaging. In the expansion of
\(\operatorname{tr} S^4\), fixing the last two vertices leaves a
bilinear sum of exactly this kind times a single sign or zero.

For the second inequality use the transitive skew matrix \(V\)
in an optimal order, so \(2K=\langle V,S\rangle\).
Its orthonormal complex eigenbasis consists of normalized vectors
\((1,z,\ldots,z^{n-1})\) with \(z^n=-1\), by geometric summation.
The eigenvalue moduli are
\(\left|\cot((2j+1)\pi/(2n))\right|\), \(0\le j<n\).
Their \(\ell^{4/3}\) norm is less than \(2n\). Indeed the sum of
their \(4/3\) powers is at most
\[
 2(2n/\pi)^{4/3}\sum_{j\ge0}(2j+1)^{-4/3}
 \le 2(2n/\pi)^{4/3}\left(1+\frac{3}{2\sqrt[3]2}\right)<(2n)^{4/3},
\]
using the midpoint integral bound for the convex summand.
For these unit eigenvectors \(v\), the sum of \(|v^*Sv|^4\)
is at most \(F\), by Jensen in an orthonormal eigenbasis of \(S\).
Hölder gives the bound on \(2K\).

As \(d\to\infty\), (1)–(3) give the exact equivalences
\[
  D\to\infty
 \iff J/\binom n4\to1/4
 \iff f/\binom n2\to1/2.
\]
They also say that every fixed induced tournament type has its
random limiting frequency. For a fixed labelled pattern on \(h\)
vertices, expand its indicator over injective choices of vertices
as a product of factors \((1\pm S_{ij})/2\). Replace one factor
at a time by \(1/2\). Fixing all other vertices leaves the two
free vertices with separate bounded weights, giving error at most
\(2K n^{h-2}\) per replacement before normalization. The diagonal
vanishes. Divide by the number of injections. Conversely random
limiting frequencies at four vertices give the diamond condition.
One complementary-tiling line reverses every arc except the path.
Modulo converse this changes only \(n-1\) arcs. Thus even \(o(n)\)
such line moves preserve the asymptotic distance criterion.

## Exact center tests

Use \(k=\lfloor(m-1)/2\rfloor\) on the
[existing center data](rule30-eight-center.md).
The last column is a certified lower bound on \(f\) from (3).

| Digits | Vertices | Square moment \(G\) | Diamonds \(J\) | Distance at least |
|---:|---:|---:|---:|---:|
| 15 | 512 | 4161504 | 709558304 | 34954 |
| 17 | 1024 | 33351232 | 11403073984 | 159423 |
| 19 | 2048 | 268040288 | 182849505184 | 703148 |
| 21 | 4096 | 2146133536 | 2928810432992 | 3032962 |
| 23 | 8192 | 17172272960 | 46886731114688 | 12872216 |

**FINITE-EXACT.** The [checker](../04-computation/experiments/eight_rule30_rank_tiling.py)
uses all digit lengths 3 through 23. It constructs both raw and
gauged tournaments and enumerates four-sets for the 18 sign matrices
of orders 1 and 2 and the center cuts through seven digits.
It checks exact distance by subset dynamic programming through
16 vertices. At larger sizes it uses the exact identities, evaluating
\(G\) by packed row comparisons. The 23-digit diamond density is
about 0.250046. Finite agreement gives no limiting estimate.

    d=$(mktemp -d)
    c++ -O3 -std=c++17 -march=native 04-computation/experiments/eight_rule30.cpp -o "$d/center"
    "$d/center" 8388608 "$d/bits"
    python3 04-computation/experiments/eight_rule30_rank_tiling.py "$d/bits"
    python3 -O 04-computation/experiments/eight_rule30_rank_tiling.py "$d/bits"
