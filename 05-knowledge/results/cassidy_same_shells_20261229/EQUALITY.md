# The gap above 159 and the two ways to cross it

**PROVED, conditional on a Moore completion.** Let $L$ be the 53-branch exterior adjacency. If $0\ne v\in\{0,1,-1\}^{2968}$ satisfies $Lv=0$, write $m$ for the number of sites of either sign. Then
$$
                 m\le208\quad\Longrightarrow\quad m\in\{159,196,208\}.
$$
Each alternative has an exact recognition test on the four erased branches and their incidence with the exterior. In particular **159 occurs if and only if** two of the erased branches have a three-element set preserved by both transports via the other erased branches, identifying endpoints by the direct matching. On that set the transports are inverse three-cycles. If this fails for all six pairs, the gap above the largest shell size 120 increases from 39 to at least 76. All claims concern arbitrary matchings, with no linearity assumption. No alternative here is claimed to extend to a degree-57 graph.

## Counting the omitted entries

Use the [earlier notation and recovery proof](../cassidy_concentration_20261229/RECOVERY.md#an-integer-null-vector-needs-159-sites-of-each-sign). The 224 erased slots fall into four classes of 56. Their internal adjacency $D$ has one matching between each class pair. Their exterior incidence $N$ has 53 ones per column and one per class in each row. Write $P=I_4\otimes J_{56}$. By the [short-route identities](../moore57_lines_20261228/COLOR.md),
$$
  LN=J-N(I+D),\qquad N^tN+D(I+D)=56I+J-P. \tag{1}
$$
As before $v$ has zero sum on each retained branch. For $w=N^t v$ the identities give
$$
    Nw=56v,\quad (I+D)w=0,\quad \sum w_i^2=112m .
$$
Here the middle identity follows by transposing the first in (1). Each class of $w$ has sum zero and mass at most $m$ on either sign.

Orient a column $i$ so $w_i=u>0$. Among its 53 exterior sites the sum of $|56v_x-u|$ is at least $u(109-2u)$ by counting $u$ positives and then possible additional opposite pairs. The earlier upper bound $6m$ loses the three omitted entries from each of the other three classes. Those nine entries have sum $-3u$, since they are read by $D+D^2-3I$ on $w$. This proves
$$
                            u(56-u)\le3m. \tag{2}
$$
In particular, for $m\le208$ write $w=56b+e$ with $b_i=0,\pm1$ and $|e_i|\le15$, since $16\cdot40>3\cdot208$. The sharper bound 13 works for $m\le195$.

## A rounding rule with the slots retained

Both $Ne$ and $(I+D)e$ have entries divisible by 56. Call a row of either matrix a carry if its sum on $e$ is nonzero. A carry sums to $56$ or $-56$, so all four terms have the same sign and magnitude at least 11.

Put $B_j=\sum_{i\in j} b_i$, $B=\sum_j B_j$, $c_j=B-B_j$. For each slot $i$ of class $j$, list the 53 rows of $N$ containing it and the three rows of $I+D$ centered at its neighbors in $D$. By (1) this list encounters each slot of every other class exactly once. The signed number of carries on the list is
$$
              \big[(N^tN+D(I+D))e\big]_i/56=e_i-c_j .\tag{3}
$$
All carries there have the sign of $e_i$. Thus every entry with $|e_i|\le10$ equals $c_j$. Every class has such an entry. In fact $|c_j|\le7$, since $\sum_{i\in j}|e_i|\le2m\le416<8\cdot56$ and rounding minimizes absolute value. Every other entry has at least one carry on its list.

### The endpoint 15 is impossible

Suppose $e_i=15$ in class $j$, reversing all signs if needed. Set $h=15-c_j$. Its $h$ carries use $h$ different entries of each other class, with total sum $41h$ over those three classes.

In class $k$ let $p_k,q_k$ count $+1,-1$ entries of $b$ respectively. The total positive mass of $e$ there is at most
$$
                208-41p_k+15q_k=208-41B_k-26q_k.
$$
Indeed each positive rounding removes a $w$ of size at least 41, and a negative rounding can supply at most 15. Summing over $k\ne j$ gives at most $41h+9-26\sum_{k\ne j}q_k$. Hence every such $q_k$ vanishes. At most nine units of positive mass in these classes go unused, so **every** positive entry of size at least 11 is used. Also $c_k\le0$, since a positive $c_k$ would contribute at least $56-\lfloor416/11\rfloor=19$ unused units.

First suppose only class $j$ has a $+15$. On every carry through it the other three entries are $13,14,14$. Write $p=\sum_{k\ne j}p_k$, so $h=15-p$. Each other class has exactly $h$ positive entries, all 13 or 14, and
$$
              199-41p_k\le14h .
$$
If $p>0$, then $h\le14$ and every other $p_k$ is positive. Thus $h\le12$. But some 14 in one of these classes needs at least fourteen carries by (3), using distinct positive entries in another of the three classes. This is impossible. If $p=0$, each other class has fifteen positive entries and at least two 13s by the mass bound. Any 13 needs at least thirteen carries, each with 15 in class $j$ and 14 in the other two classes. Thus each of the three classes has at most two 13s. This gives at most six in total, whereas the fifteen carries at $i$ require fifteen distinct 13s.

Now suppose two or more classes have a $+15$. Applying the first paragraph to both gives $q_k=0$ and $c_k\le0$ for every $k$, hence $b=0$. Here $e=w$, so $(I+D)e=0$. Each class has exactly fifteen positive entries. Every one of these occurs in exactly $e_i$ positive rows of $N$ by (3). In each class their sum is therefore $m$. No entry can be 11, since eleven carries would require eleven 15s in another class, costing at least $11\cdot15+4\cdot11=209$.

For the sixty positive entries put $d_i=15-e_i\in\{0,1,2,3\}$. Their squares $\sum e_i^2$ sum to $56m$ by counting the contributions to positive rows. Thus
$$
           \sum d_i=900-4m,\qquad \sum d_i^2=13500-64m.
$$
The inequality $d_i^2\le3d_i$ forces $m=208$. There are then eight entries with $d_i=1,2$ by subtraction, and at least eighteen with $d_i=3$ by the first sum. Each occurrence of a 12 on a positive row requires a 14 on that row, since the four deficits sum to four. But $18\cdot12>8\cdot14$. This excludes 15 and, by reversal, $-15$.

### The only remaining carry pattern

All carries now use four equal entries $+14$ or four $-14$. Suppose only positive carries occur. Every class consists of $n_j$ copies of 14 and $56-n_j$ copies of $c_j$. Write $h_j=14-c_j$. The mass bound permits at most fourteen actual $+14$ and at most four $-42$ entries of $w$ per class, so $n_j\le18$. By (3), $h_j\le n_k$ for any $k\ne j$. Summing $e$ in each class gives
$$
                 n_j h_j=-56B=56t,\qquad\sum h_j=56+3t
$$
with $1\le t\le5$ since $h_j\le18$. The largest two values $h_1\ge h_2$ after relabeling must satisfy $h_1h_2\le56t$. Yet
$$
   h_1h_2\ge h_1(56+3t-h_1)/3
           \ge (14+3t/4)^2>56t,
$$
by monotonicity up to 18. This excludes one sign of carry alone.

If both signs occur, each class has at least 28 entries of magnitude 14. Indeed from another class $k$ take a $+14$ and a $-14$ and use (3) to demand $(14-c_k)+(14+c_k)$ distinct entries. A nonzero $c_j$ would now cost at least $28\cdot14+28>416$. Thus all $c_j=0$. Even one magnitude 42 in $w$ would cost the same excess, so $w=e$. The sign budgets force exactly fourteen $+14$ and fourteen $-14$ in each class. Hence $112m=4\cdot28\cdot14^2$, or **$m=196$**.

## Three recognition tests

**No carries.** Then $e_i=c_j$ everywhere by (3) and $\sum c_j=0$. In each nonzero class there are $t_j=|c_j|$ marked slots with $b_i=-\operatorname{sgn}(c_j)$, because $|w_i|\le53$ and $\sum_{i\in j}b_i=-c_j$. Here $3\le t_j\le7$ and
$$
                   2m=\sum_j t_j(56-t_j).
$$
There can only be two nonzero classes, with equal $t$, and $m=t(56-t)$. These give $t=3$ for **159** and $t=4$ for **208**.

Name the positive and negative classes of $b$ by $A,C$. Since $v=Nb$ and $(I+D)b=0$, the $t$ marked slots in $A$ match the $t$ marks in $C$ directly. On each of the other two branches the neighbors of the positive and negative sets must coincide. These conditions are exactly the invariant-set test in the opening statement with size $t$. Conversely this test gives $(I+D)b=0$ and $Lv=0$ by (1). Each positive mark has all three unavailable destinations in the negative set, so it shares an exterior row with precisely $t-3$ negative marks. This gives $m=53t-t(t-3)$ as claimed. At $t=3$ there are no such shared rows and all three routes give distinct outputs, forcing the two inverse cycles. One can therefore find every minimum vector up to sign by testing the three-cycles of one permutation against the other on each of the six endpoint pairs.

**The 196 case.** It occurs exactly when there are disjoint sets $U,V$ in the erased graph, each with fourteen slots per class, satisfying both requirements below.

1. Each is a perfect code in $D$, meeting each closed neighborhood once.
2. For each set, the exterior rows meeting it in all four coordinates form an orthogonal array of 196 rows on its fourteen labels per coordinate. Thus each ordered pair in any two different coordinates occurs exactly once.

Indeed take $U,V$ to be the positive and negative supports of $w$. Equation (3) now gives fourteen carries per marked slot, all in $N$ since $(I+D)w=0$. Each pair of same-sign marks in different classes therefore lies on one such row. This gives the arrays, and the closed neighborhoods of same-sign marks in $D$ are disjoint by the short-route condition. Their sizes sum to 224.

Conversely put $a=N1_U$ and $d=N1_V$. Each equals four on its 196 rows and is otherwise zero or one by pair uniqueness. The sets of fours are disjoint, and each list has $56\cdot53-4\cdot196=2184$ ones. From (1), since $(I+D)1_V=\mathbf1$,
$$
            a^t d=56^2-4\cdot14^2-3\cdot56=2184 .
$$
The ones must coincide. Hence $v=(a-d)/4$ has the required signs and $Lv=0$ by (1).

## How 159 constrains the 53 branches

Identify the two sets of three marks by direct transport and use indices modulo three. Name the other erased classes $B,E$ and their relevant slots $B_i,E_i$ so that the edges in $D$ include
$$
  A_i C_i,\qquad A_i B_i,\quad B_i C_{i+1},\qquad
  A_i E_i,\quad E_i C_{i-1}.
$$
There are no edges $B_i E_j$ amongst these twelve slots. The first two forbidden destinations share $A_i$ or $C_{i+1}$ and the remaining one, $E_{i+1}$, is already at distance three via $C_{i+1},A_{i+1}$.

Write $T_u$ for the exterior line of slot $u$. The six signed lines $T_{A_i},T_{C_i}$ are disjoint. Each contains one point on each retained branch. Inside their union the twelve pairs of distinct lines other than $T_{A_i},T_{C_i}$ with equal index must each have a **matching of exactly 52 edges** in $L$. The three omitted pairs have none. Moreover if $s$ of the 318 vertices are isolated in this induced graph, then $0\le s\le3$ and the degree counts are
$$
                 n_0=s,\qquad n_2=12-2s,\qquad n_4=306+s.
$$

To see this, any exterior point can have at most one neighbor on a given line. It misses that line $T_u$ exactly when it belongs to one of the four lines indexed by the closed neighborhood of $u$ in $D$, by (1). Of the six auxiliary lines in $B,E$, precisely $T_{B_{i+1}},T_{E_{i-1}}$ meet $T_{A_i}$, each once. Their two slot labels are respectively adjacent to $A_{i+1},C_{i-1}$ and $A_{i-1},C_{i+1}$. Thus each of the four required matchings at $T_{A_i}$ misses one slot, in pairs of failures at two possibly coincident sites. The same reasoning applies to $T_{C_i}$, with the very same two auxiliary lines. Their unique mutual intersection cannot belong to both $T_{A_i}$ and $T_{C_i}$. Hence at most one isolated site per index, proving the counts.

There are at most $790020$ minimum vectors up to sign across the $\binom{57}4=395010$ quartets at one root, hence at most two on average. Indeed choose the endpoint pair and one of 55 intermediate branches. Its transport in the direct gauge has at most 18 three-cycles. Each determines at most one partner intermediate branch since the required inverse step at one slot determines the branch. Count each configuration twice to obtain $\binom{57}2\cdot55\cdot18/2$. This bounds vectors, not the number of charts admitting one.

## What the erased graph alone allows

For either $t=3$ or $4$ label each erased branch by $0,\ldots,55$. Use identity matchings from $A$ to the other three branches. Let $P$ cycle $0,\ldots,t-1$ and $t,\ldots,55$ separately in increasing cyclic order. Use $P$ from $B$ to $C$, $P^{-1}$ from $E$ to $C$, and $x\mapsto x+8\bmod56$ from $B$ to $E$. This gives the required invariant set and girth at least five in $D$. With the last edge type removed, the two cycles of $P$ have lengths at least three, so the triangles and the quadrilateral are excluded. The last matching must avoid $x,Px,P^2x$ to exclude paths of length two and three between its endpoints. It exits the small block there, and within the larger block its shift is 8 or $8-t$, both allowed.

For $t=4$ even the [218-table example](../moore57_six_20261227/SIX.md#one-permutation-checks-all-the-projections) has the invariant sets. On the pair $01$ the two intermediate transports are independent binary translations, so every orbit of the group they generate has size four. That grouping was separately excluded from completion. The six-table construction for $t=3$ does not supply the 2,968 rows. The outstanding question for a minimum vector is whether the twelve required matchings on the six lines can coexist with the remaining matching and unique-route conditions.
