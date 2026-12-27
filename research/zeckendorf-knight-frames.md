# Which Fibonacci frames recover the knight quotient?

**PROVED with FINITE-EXACT certificates.** Use the two nested
[Zeckendorf corners](zeckendorf-walsh-39.md#2-the-changing-fibonacci-corner-and-the-39-tree-labels),
allowing independent projective relabellings on the two axes.
Exactly eight of 3,136 ordered frames resolve the line and knight
filtration in binary coordinates. None of those eight gives a
unimodular knight minor in the specified signed lift. Two frames of
middle readings suffice over the integers if they can be pooled.
Four are optimal for readings required to annihilate the knight moves
separately in each frame. These last two minima refer to the task of
recovering the nine residual coordinates among the 224 frames passing
the first binary test. The lower bounds hold already over the rationals.

## 1. Two different nines

Write $K=GQ$ for a board with all four line families zero, where
$G=(X-1)(Y-1)(X-Y)(XY-1)$. Use the signed lift
$$
 L=G(X-1)(Y-1).
$$
Modulo 2 this is exactly the full knight neighbourhood centered at
$(2,2)$, as in [the earlier factorization](eight-binary-tilings-and-chess-lattices.md#a-sharper-test-with-the-actual-knight-moves).
Over the integers it is a particular signed polynomial with
multiplicities. All statements about odd primes below use this lift.
The 16 translates $X^aY^bL$, $0\le a,b<4$, are independent.

Let $V$ consist of the row and column totals $r,c$ of the $5\times5$
matrix $Q$, with $\sum r_i=\sum c_i$. Both the map onto $V$ and the
description of its kernel hold over the integers and over fields.
An arbitrary pair of margins is realized on row zero and column zero.
Zero margins mean precisely $(X-1)(Y-1)\mid Q$. Thus the successive
dimensions of line data, knight moves and the residual quotient are
$39,16,9$. In coordinates of $Q$ the last nine are represented by
the nine cells $i=0$ or $j=0$.

This nine differs from the [nine lost at logarithm start two](zeckendorf-walsh-39.md#4-an-ordered-reading-at-consecutive-integers).
Over $\mathbb Q$, transpose of $K$ induces $Q\mapsto-Q^\top$.
Consequently $V$ has symmetric and skew dimensions 4 and 5,
whereas the nine-dimensional logarithmic kernel is entirely skew.
There can be no transpose-equivariant isomorphism between them.

## 2. Exact frame test

Write $7=\infty$ on the projective line over $\mathbb F_7$.
Take the nested label sets $U_0=\{0,1,2\}\subset S_0=\{0,1,2,4,5\}$.
Apply $g\in\mathrm{PSL}_2(7)$ by $x\mapsto(ax+b)/(cx+d)$ with
$ad-bc=1$. A flag $(S,U)$ is the image of $(S_0,U_0)$.
The 168 permutations give 56 flags, one per five-set.
For example the nonidentity elements stabilizing $S_0$ cycle each
of $\{0,1,2\}$ and $\{3,6,7\}$ and fix 4 and 5. Counting determinant-one
matrices and reducing the permutations verifies the full statement.
Use a second independently chosen flag $(T,W)$ for the column axis.
Keep the physical order of rows and columns fixed. Only the cells
observed change.

The exterior is the complement of $S\times T$, the middle is
$M=(S\times T)\setminus(U\times W)$ and the center is $U\times W$,
of sizes $39,16,9$. On a set of cells $C$ let $G_C$ be the matrix
of the 25 translates of $G$ restricted to those cells, translates as
columns. Define $L_C$ similarly with 16 columns. All lists have
lexicographic order.

* Require $G_{S\times T}$ invertible modulo 2. Equivalently, the 39
  exterior cells alone support a unique representative of every binary
  line class, by subtracting a unique ghost to clear the 25 other cells.
* Next require $D=L_M$ invertible modulo 2. Then a knight correction
  on a ghost can clear its 16 middle entries uniquely. The remaining
  nine central values in the restricted square determine the quotient,
  since that square already determines the entire ghost.

The first condition holds 224 times. For identical axes its ranks
16,18,20 have frequencies 4,18,34 and full rank never occurs.
There is a structural reason. Symmetric $Q$ has dimension 15 and
produces alternating $GQ$ even in characteristic two, by pairing
opposite coefficients and using the zero diagonal of $G$. On equal
five-sets there are only ten independent alternating entries.
Thus at least five dimensions are lost.

Of the 224 first passes exactly eight pass the second test. For all
eight $|\det G_{S\times T}|=1$. Their entire list is given by the
following four pairs and their transposes, with each string a set
of digits.

| $S$ | $U$ | $T$ | $W$ | $\lvert\det D\rvert$ |
|---|---|---|---|---:|
| 02356 | 056 | 12346 | 236 | 783 |
| 02356 | 056 | 13456 | 145 | 783 |
| 12346 | 236 | 34567 | 367 | 147 |
| 13456 | 145 | 34567 | 367 | 147 |

The absolute determinants are $783=3^3\cdot29$ and $147=3\cdot7^2$.
Their respective ranks modulo $(3,7,29)$ are $(14,16,15)$ and
$(15,15,16)$. Thus the cokernels are respectively
$\mathbb Z/3\oplus\mathbb Z/261$ and $\mathbb Z/147$ by Smith theory.
The first binary obstruction disappears precisely when the two axes
are appropriately chosen. An integral obstruction remains on all eight.

## 3. Pooling versus requiring the knight moves to cancel locally

Let $E=G_M$. The unknown is a single ghost $GQ$, observed on several
middle sets. From one frame, the rational linear readings independent
of all knight corrections are exactly
$$
                  \{wE:wD=0\}.
$$
Here $E$ has full row rank by the first test. Its locally available
dimension is $16-\operatorname{rank}D$. Over all 224 frames the exact
counts for dimensions $0,1,2,3$ are $40,116,64,4$. The four
three-dimensional spaces **together** have rank six, by rational
elimination. To reach nine using three frames all would need dimension
three. This proves the lower bound of four even if frames are chosen
adaptively for linear measurements, by following the zero transcript.

The following four frames attain the bound.

| frame | $S$ | $U$ | $T$ | $W$ | local rows |
|---|---|---|---|---|---:|
| A | 12456 | 456 | 01267 | 267 | 3 |
| B | 01237 | 037 | 12356 | 123 | 2 |
| C | 12345 | 135 | 01237 | 037 | 2 |
| D | 12346 | 236 | 01367 | 013 | 2 |

The nine explicit integer rows $w$ appear in the
[checker](../04-computation/experiments/zeckendorf_walsh_39.py)
under `certificates`. Each annihilates its own knight matrix. Applied
to $E$ and restricted to the nine representatives of §1 they give a
matrix of determinant $-1$. Hence the reconstruction works integrally.

If the readings can be pooled before cancelling the moves, concatenate
the two $E$ matrices of C and D. Take all 16 rows of C and rows
$0,2,3,4,5,7,8,12,14$ of D, zero based. This minor has determinant
$-1$ and recovers all 25 entries of $Q$. In particular the nine
margins are recovered. One frame cannot recover the margins by
itself since at most three independent linear readings factor through
them. Equivalently its kernel is not contained in the kernel of the
margin map. This distinguishes the two minima without assuming that
a nonlinear decoder could invert a linear map on collapsed fibres.

## 4. The two and three independent constraints

Use the [seven projective Walsh signs](chan-pak-seven-cut-prefix.md#5-what-the-39-chart-remembers)
from $\phi=(7,6,4,1,2,5,3,0)$, $s_i=(-1)^{u\cdot\phi(i)}$,
$1\le u\le7$, with binary dot products. On an integral ghost define
$C_u=s^\top K s/4$. The row and column zero sums prove integrality
by writing $s=\mathbf1-2b$. Orthogonality and trace zero give
$\sum_u C_u=0$, so retain the first six.

On the 25 translates of $G$ these six readings generate $\mathbb Z^6$.
The shifts $(0,1),(0,2),(1,2),(1,4),(2,4),(3,4)$ give a unimodular
minor. On the 16 translates of $L$ only the six shifts $a<b$ are
needed by antisymmetry. Indeed for each sign row put
$$
 d_i=(s_i-2s_{i+1}+s_{i+2})/2,\qquad
 u_a=d_a+d_{a+2},\quad v_a=d_{a+1}.
$$
Expanding $(X-Y)(XY-1)$ gives precisely $u_a v_b-v_a u_b$.
The resulting six by six matrix has determinant $49$. The obstruction
to matching a ghost's readings by knight moves is the **single**
congruence
$$
 (0,-21,12,-12,-2,-17)\cdot(C_1,\ldots,C_6)
       \equiv q\cdot(c-r)\equiv0\pmod{49},\qquad
 q=(0,17,-14,24,-13).
$$
The equality of the two forms is checked on all 25 translates.
It vanishes on knights and takes value 1 on $X^2Y^4G$. The index
49 proves sufficiency. The exact chart matters. Normalize a general
bijection by translating label 7 to zero, sending the first two
other vectors to 1 and 2 and the first outside their span to 4.
These affine changes preserve the absolute determinant by cancelling
constant signs, permuting the seven rows and using their zero sum.
The 30 normal forms have absolute determinants $0,15,30,49,57,66,121$
with frequencies $18,2,2,2,2,2,2$. A linear seven-cycle is neither
necessary nor sufficient. For example $12457360$ gives a linear cycle
and determinant of magnitude 121, while $12456370$ gives a nonlinear
cycle and magnitude 49.

Work now modulo 7. The equal-total margin space $V$ has dimension nine.
For one test the common part $(r+c)/2$ has dimension five and the
sum-zero difference $c-r$ drops from four to three. This gives
$3+5=8$ remaining dimensions. With the opposite half-turn the second
test uses the reversal $q^*$ of $q$. They are independent on the
zero-sum space, by evaluation on $e_0-e_2,e_4-e_2$. This gives
$2+7=9$ as two answers and seven undetected dimensions.

All four quarter-turn tests are the differences around the cycle of
four potentials $q\cdot r,q\cdot c,q^*\cdot r,q^*\cdot c$ in this
order, up to sign. This follows by transposing and reversing margins,
since $G(Y,X)=-G(X,Y)$ and $X^3G(X^{-1},Y)=-G(X,Y)$.
The same two unit differences allow all four potentials to vary
independently. Thus the full test has rank three and kernel $K_0$ of
dimension six. Let $U_0'=V/K_0$. The natural filtration of $\bigwedge^2 V$
has pieces
$$
 \bigwedge^2 K_0,\qquad K_0\otimes U_0',\qquad \bigwedge^2 U_0'
$$
of sizes $15,18,3$. So the opposite pair, full family, common
kernel, mixed part and whole exterior square give exactly
$2,3,6,18,36$. The mixed part is half the total because
$2ku=\binom{k+u}{2}$ iff $(k-u)^2=k+u$. For $k\ge u$ these are
successive triangular numbers $k=T_r,u=T_{r-1}$ with $r=k-u$.
Here $r=3$ gives precisely the [Moore midpoint pair](zeckendorf-walsh-39.md#3-odd-functions-and-the-two-figurate-axes).
It also gives $k+u=9$ and $\binom92=T_8=36$.

**A check against identifying two factors of 49.** For each of the
four determinant-147 frames, choose a nonzero row of
$\operatorname{adj}(D)$ modulo 7 and apply it to $E$. This vanishes
on the knight space. These four forms on the quotient have rank three.
Together with the four rotated Walsh tests they have rank **six**
modulo 7. Hence the two three-dimensional spaces intersect trivially.
The identical prime power in the integer determinants does not identify
their constraints.

## Reproduction and scope

Run `python3 -B 04-computation/experiments/zeckendorf_walsh_39.py`.
The [output](../04-computation/experiments/zeckendorf_walsh_39.txt)
records the exhaustive universes and determinant checks. Independent
orbit enumeration and rational elimination reproduced the two recovery
minima. Both normal and optimized Python runs agree.

These are changes of coordinates and exact constraints on signed boards.
Actual digit tables are nonnegative and arise from particular tournament
words. The 49-congruence tests membership of a signed image after projecting
to six comparisons. It does not force any inequality on the negative parts,
a word construction, or survival of the last digit.
