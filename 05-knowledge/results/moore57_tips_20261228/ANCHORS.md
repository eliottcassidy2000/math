# One pair of branches, 224 local tests

**PROVED.** Assume a 53-branch exterior of girth at least five. Fix any two branches $A,B$. Only for the 224 missing edges $e=xy$ across $A,B$, form
$$
 W_e=N_M[x]\cap N_M[y].
$$
Require $|W_e|\le61$, equivalently $\lambda(x,y)\le59$. Let $S_e$ consist of the members that are alone in their branch within $W_e$. Retain
$$
              T_e=\{z\in W_e:S_e\subseteq N_M[z]\}.
$$

The following three requirements, together with the size bound just given, characterize completion.

1. Each $T_e$ meets all 53 branches.
2. No two distinct $S_e$ share two points.
3. Each $T_e$ is a clique, and no two distinct $T_e$ share two points.

The first two tests already fix every point of every proposed line. Thus requirement 3 can be postponed until all choices are forced.

## The counting step

In a completion each $W_e$ contains its line plus at most six outsiders. Its singletons therefore belong to the line, and there are at least 47 of them. Any outsider meets at most three points on a line. Thus $T_e$ is exactly the line and the three requirements follow.

Conversely, suppose only 1 and 2 hold. Then $S_e\subseteq T_e$, since the sole member of a branch must survive. There are at least $53-(61-53)=45$ singleton points. If any point $z$ lies in five of the $T_e$, then each corresponding $S_e\setminus\{z\}$ supplies at least 44 neighbors of $z$. By requirement 2 their union has size at least $5\cdot44-\binom52=210$, greater than 208. Hence every point appears at most four times. But the minimum incidence count $224\cdot53$ is exactly $2968\cdot4$. Therefore each $T_e$ already has one point per branch and every point occurs four times.

One must still ensure that the non-singletons within each $T_e$ are adjacent in $M$. With requirement 3 the edge count forces a partition into 224 lines. Apply [uncolored recovery](../moore57_lines_20261228/COLOR.md).

## A linear feasibility version with no nonedge bound

Use variables $v_e\ge0$ supported on $W_e$ with sum one on each branch. Require
$$
 (I+L)v_e\le\mathbf1,\qquad
 v_e(y)+v_e(z)+v_f(y)+v_f(z)\le3\quad(e\ne f,\ y\ne z).
$$
Every completed geometry supplies the line indicators. Conversely the first inequalities force every positive point to equal or be adjacent in $M$ to every unit point of its column. A direct edge or common $L$-neighbor would give a sum greater than one. Thus all supports lie in $T_e$. The second inequalities imply requirement 2, since every singleton has value one. The counting step forces each $T_e$ to have exactly 53 members, so all variables are binary. The first inequalities now imply completeness and the second inequalities give requirement 3. Hence the relaxation is exact and any feasible assignment is unique. To implement it one may first run the counting step and then just check the forced indicators.

## With the induced-subgraph exclusion

For this version drop the 61-point bound and require only that every edge of $M$ has $\lambda\le97$ and that $M$ avoids an induced $K_9$ missing an edge. These conditions are necessary by [the seven common neighbors argument](SMALL.md). Then **requirement 1 alone** characterizes completion. It puts all $S_e$ inside $T_e$ and makes $S_e$ a clique. Each $W_e$ has at most 99 points and therefore at least $2\cdot53-99=7$ singletons. Any nonadjacent surviving pair would have at least seven common neighbors forming a clique, impossible. Thus $T_e$ is a line. Different subscripts cannot give the same line since they name different $A,B$ edges. Two such lines sharing an edge have at least $104-97=7$ members in common. A point peculiar to one line misses the point of its own branch on the other, again contradicting the forbidden configuration. This recovers the edge partition. With neighborhoods represented as bit sets, filtering uses a single pass over each bounded list of singleton points followed by a branch coverage test.
