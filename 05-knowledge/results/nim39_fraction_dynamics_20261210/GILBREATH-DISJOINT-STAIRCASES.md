# The price of disjoint triangles in the prime difference array

**REFUTED on the infinite prime array by finite witnesses.** One layer of disjoint top-attached Young triangles cannot cover the orange cells while staying strictly inside $x>t$. Even covering just the sixes fails at the sharper line $x\ge3t$.

**PROVED for arbitrary masks.** The first integer slope that guarantees two disjoint layers inside $x>t$ is 3. The exact real threshold is $1+\sqrt2$ for cell centers. At slope 3 the construction even clears the closed cell boundaries. Applying the full upper bound to the infinite prime array is **CONDITIONAL** on the orange slope conjecture. A separate [prime theorem](GILBREATH-RARE-CUTS.md) forces very large merged pieces even for shallow sixes.

## What the boundary has to miss

Index the odd primes by $q_0=3$. Use $g_x=(q_{x+1}-q_x)/2$ and $A(t,x)=(D^t g)_x$ with $D$ the absolute adjacent difference. Mark $A\ge h$, where $h=2$ selects raw heights at least four and $h=3$ selects raw heights at least six. In the [older overlapping problem](GILBREATH-NESTED-STAIRCASES.md) the mark at $(x,t)$ forces inclusion of its subintervals. Its base is $[x,x+t+1)$, a set of integer columns. A tile on $[a,b)$ consists of the cells whose bases are subintervals of it. This convention fixes the top row, orientation and shape of each piece. All tiles are finite and may also cover unmarked cells.

**Component criterion.** Join two marked bases whenever they share a column. For every connected component take the span $[a,b)$ of its bases. A disjoint cover inside any region closed under taking subintervals exists iff every such span is finite and its apex $(a,b-a-1)$ belongs to the region. When feasible these spans give the unique minimum footprint.

Two tiles share a cell iff their top rows share a column. Thus two joined marks must lie in a single tile. This propagates along every finite path. The union of intersecting intervals in a connected family is an interval, so different spans are disjoint. Taking one tile per span now proves both directions, including for infinitely many components. Geometrically this demands disjoint cell interiors. The impossibility persists if even touching between pieces is prohibited.

For an outer line $x=st$, $s>0$, put $d=b-a-1$. Center clearance requires $a>sd$. Clearance of every closed unit square centered at the covered cells requires $a>sd+(1+s)/2$, since the closest corner subtracts that much. All constraints are weakest away from the apex. For a free choice of outer staircase $x>f(t)$, the exact test is
$$
 f(t)<\min\{a:\text{a forced span starting at }a\text{ has }d\ge t\}
$$
for nondecreasing $f$ and center clearance, with empty minimum $+\infty$. In particular if all starts are positive, *some* nonnegative nondecreasing unbounded integer $f$ works iff all components are bounded. Take the smaller of $t$ and the displayed minimum minus one. Only finitely many disjoint spans can start below any fixed column. This flexible infinite question is **OPEN** for prime orange. A prescribed positive slope puts a much stronger restriction on the widths.

## First forced collisions

**FINITE-EXACT.** Each row of this table gives the first failing prefix $[0,b)$ in gap columns. Its last prime is $q_b$. The tested condition covers *all* cells in the tiles.

| marks | required centers | forced span | apex $(x,t)$ | $q_b$ |
|---|---|---|---|---:|
| orange | $x>3t$ | $[21,29)$ | $(21,7)$ | 127 |
| orange | $x\ge3t$ | $[21,30)$ | $(21,8)$ | 131 |
| six or higher | $x\ge3t$ or $x>3t$ | $[22,31)$ | $(22,8)$ | 137 |
| orange | $x\ge t+2$ | $[85,170)$ | $(85,84)$ | 1021 |
| orange | $x>t$ | $[85,171)$ | $(85,85)$ | 1031 |

The first sharp-line merger is $[21,29)$ with $[22,30)$. Removing the fours still leaves $[22,30)$ with $[23,31)$, of raw heights 6 and 8. Their forced apex has raw height 2. That explains how the covering condition can fail in a protected cell. The two actual contacts $[21,29)$ and $[24,33)$ would themselves force width 12 if placed on one sheet.

For the strict unit line a shortest connecting chain is

~~~text
[85,90)   [88,94)   [93,96)   [95,98)    [96,110)   [109,116)  [113,120)
[118,130) [129,136) [135,147) [144,155)  [154,162)  [160,169)  [168,171)
~~~

The maximal reachable right end advances fastest by always taking the furthest extension with at least one shared column. Induction on the number of intervals proves minimality. A chain of 45 already forces $[85,388)$, whose apex misses strict clearance by 218 integer columns. Every marked cell tested through prime 4000 individually clears the unit line even as a closed square. Adding later primes can only add obligations, so none of these obstructions disappears on the infinite tape.

## Exact number of layers for an infinite wedge

**PROVED.** Fix real $p>1$. Suppose all marks have $x\ge1$ and $x\ge pt$. Cover them inside $x>t$ using layers of pairwise disjoint tiles on each layer. The least number guaranteeing this for *every* such mask is
$$
 k(p)=\left\lceil\frac{\log 2}{\log(2p/(p+1))}\right\rceil .
$$
For $p=1$ even arbitrarily many finite layers cannot give that guarantee. These lower bounds already hold for marks of absolute differences on positive integer tapes.

Write $c=1+1/p$. The longest required base starting at $x$ ends at $\lfloor cx\rfloor+1$. From $a_0=1$ use
$$
 [a_i,2a_i),\qquad a_{i+1}=\lceil 2a_i/c\rceil .
$$
Each tile clears the unit line and covers every required base starting at $a_i\le x<a_{i+1}$. Since $(2/c)^k\ge2$, tile $i+k$ starts at or beyond $2a_i$. Color by $i\bmod k$.

For necessity require every longest base. If a tile $[a,b)$ covers one at $x$, then $a\le x<b/c$ and $c<b/a\le2$. Weight each demanded start by $1/x$. For $X\le x\le X^2$ every useful tile lies in $[X/2,2X^2]$, with logarithmic length at least $\log c$. At multiplicity at most $k$ their total logarithmic length is at most $k(\log X+\log4)$, hence there are $O_{c,k}(\log X)$ useful tiles. Each accounts for at most
$$
 \log(b/a)-\log c+O(1/X)
 \ \le\ (1-\log_2 c)\log(b/a)+O(1/X)
$$
of the demanded weight. Sum and divide by $\log X$ to get $1\le k(1-\log_2 c)$. For $c=2$ the longest bases already touch the forbidden line. The argument also rules out smaller maximum overlap without any layer assignment.

Here is a realization of the dense mask adapted from the [boundary inversion](GILBREATH-STAIRCASE-TOURNAMENT.md). Write $X(i,j)=A(j-i-1,i)$. For each $j\ge1$ let $b_j$ be the greatest forbidden start $0\le i<j$, counting 0 as forbidden. Allowed starts satisfy $i\ge1$ and $j\le\lfloor ci\rfloor+1$. The $b_j$ increase by 0 or 1. Prescribe $X(b_j,j)=1$ and for $i>b_j$ set $X(i,j)=X(i-1,j)+X(i-1,j-1)$ in increasing $i$. Both terms are at least one, since $b_{j-1}\le b_j$. For $i<b_j$ take actual absolute differences in decreasing $i$. Both parents are at most one by the step bound. The sum rule enforces the same difference identity in reverse. Thus the positive diagonal $g_i=X(i,i+1)$ realizes exactly the desired mask. No prime realization is asserted.

## Two layers with a full square of clearance at slope three

**PROVED.** If $x\ge2$ and $x\ge3t$ for all marks, start at $a_0=2$ and use
$$
 [a_i,2a_i-1),\qquad a_{i+1}=\lceil3(2a_i-1)/4\rceil .
$$
The starts are $2,3,4,6,9,13,19,\ldots$. The longest base fits up to the next start by the same floor calculation. Each apex has $x-t=2$, so every closed square misses the line by at least one in $x-t$. Further $a_{i+2}\ge 9a_i/4-15/8\ge2a_i$ for $a_i\ge8$, and direct substitution works for $2\le a_i<8$. Thus even closed tiles **on a common layer** have at least one unused column between them. Consecutive layers do overlap. This gives the exact answer two for the prime array **if** the sharp orange conjecture holds, since $g_0=g_1=1$ and the single-layer obstruction is unconditional. For the finite through-4000 array the answer is unconditionally two.

Reproduce the table, chains, cut test and integer recurrences from this directory with `python3 -B gilbreath_disjoint_staircases.py`. The program inserts marks by right endpoint. Every prefix is complete because a binary row stays binary. It also tests the two-arm criterion on all five interior cuts of every length-six tape over $0,\ldots,4$ at both thresholds.
