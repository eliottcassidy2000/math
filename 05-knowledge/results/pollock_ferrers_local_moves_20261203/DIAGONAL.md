# A unit step on five equal tetrahedral rows

**PROVED.** Infinitely many five-row diagrams of equal tetrahedral rows admit an edit that adds one cell. The very same five index changes also add exactly one to the sum of five octahedral numbers. The largest index change has order the square root of the starting index. That order is necessary on any such unbounded sequence of equal-row tetrahedral diagrams, even if octahedral height is ignored.

## A Pell construction

Write $F(a)=(a^3-a)/6=\binom{a+1}{3}$ for $a\ge1$ and $O(a)=4F(a)+a$. In identities extend $F$ to all integer arguments by its odd polynomial. Given five integer offsets $h_i$, let $S_j=\sum_i h_i^j$. Expanding the cubic gives
$$
6\left(\sum_i F(a+h_i)-5F(a)\right)=(3a^2-1)S_1+3aS_2+S_3.
$$
When $S_1=-s<0$ and $\sum_i F(h_i)=1$, selecting $a=S_2/s$ cancels the two terms quadratic in the scale. If $a$ is integral and the indices stay positive, this gives a tetrahedral unit step. The octahedral step is $4-s$. [Earlier identity between the two solids](../pollock_dual_solids_eight_bridge_20261203/README.md)

For $s=3$ take a positive solution of $y^2-8x^2=17$ with odd $y$, and put
$$
 h=\left(-1-x,-1+x,(1-y)/2,(1+y)/2,-2\right),\qquad a=5+2x^2.
$$
Here $S_1=-3$, $S_2=15+6x^2=3a$, and $S_3=3$ by the norm equation. Starting at $(x,y)=(1,5)$, iterate $(3x+y,8x+3y)$. The norm and the parity of $y$ are preserved, and $x$ grows. Since $y\le5x$ for $x\ge1$, every $a+h_i\ge2$. The first edit takes the index list $(7,7,7,7,7)$ to $(5,5,5,7,10)$:
$$
 5\cdot56+1=3\cdot20+56+165,\qquad
 5\cdot231+1=3\cdot85+231+670.
$$
The next starting index is 133. Each example links the two different starting totals determined by a common index list. No prescription of the starting total is used.

A companion family keeps the octahedral total fixed. Take
$h=(7,-5,-6,r,-r)$ for any positive odd $r$. Since $56-20-35=1$, we have $\sum F(h_i)=1$, $s=4$ and $a=(55+r^2)/2$. The tetrahedral total increases by one with no change in the octahedral total.

## Why the offsets must grow

Consider any five-slot representation of $5F(a)+1$ with $a\ge2$. Encode an omitted row by index 1. If the final sum of indices exceeds $5a$, the increasing convex function $F$ has total at least $4F(a)+F(a+1)$, by balancing integer indices. If the index sum equals $5a$, an unequal list costs at least
$F(a+1)+F(a-1)-2F(a)=a$ extra cells, again by balancing, while the equal list adds zero. Thus the sum of offsets is negative. Writing $R=\max_i|h_i|$, the expansion and $|S_3|\le R S_2$ imply
$$
 5R^2(3a+R)\ \ge\ 3a^2+5.
$$
Consequently $R=\Omega(\sqrt a)$. The Pell offsets have $R=O(\sqrt a)$, so the scale is attained infinitely often.

Ferrers cell transport is a different measure. For sorted lengths of adjacent diagrams $u,v$ of areas $n,n+1$, the smallest number of old cells removed from their diagram positions is $n-\sum_i\min(u_i,v_i)$. At the first step when the longest row reaches or exceeds a given tetrahedral denomination $T_j$, the previous longest row was at most $T_{j-1}$. At least $T_j-T_{j-1}-1$ old cells must move. Along a path from zero to $N$ with at most $k$ rows the final longest row is at least $N/k$. Choosing $j$ as the first index with $T_j\ge N/k$ shows that some step transports $\Omega((N/k)^{2/3})$ cells as $N/k$ grows. A rule that keeps one whole row can therefore still require large cell movement elsewhere. [Checker](moves_check.py)
