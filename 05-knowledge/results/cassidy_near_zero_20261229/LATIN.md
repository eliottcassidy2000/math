# The 2,968 Latin squares cannot coexist

**PROVED conditional on two completions with the same erased data, with a FINITE-EXACT inequality check.** The [previous 7,420-edge lower bound](../cassidy_same_shells_20261229/TRADES.md) has an impossible equality case. Any two *distinct* completions fixing the same labeled tree, the same four erased branches, their internal matchings and the same exterior incidence must replace at least
$$
                            \boxed{8,160}
$$
old edges among the 53 retained branches. No construction attaining this new bound is asserted.

The obstruction at 7,420 is immediate once the squares are compared at opposite ends of an edited edge. The stronger estimate also uses how a square interacts with **unchanged** contacts. Compare the [earlier independence argument for minimum-degree changed seams](../moore57_metagraph_seams_20261124/ANCHORED-TRADES.md#two-minimum-degree-branches-cannot-share-an-edited-seam). Here we count changed neighbors at individual leaves.

## A Latin square forces a defect at the other end

Write the two exterior graphs as $L=C+B$, $L'=C+R$, with $C$ common edges, $B$ removed edges and $R$ added edges. Sets of neighbors are indicated by parentheses. Put $d_v=|B(v)|=|R(v)|$, $n=2968$ and $D=|E(B)|$. Each moved vertex has $d_v\ge5$ by the [five-coordinate test](../cassidy_same_shells_20261229/TRADES.md#five-coordinates-for-one-move). The coordinates are its retained branch and its four erased labels. For any $p\in B(v)$, exactly five distinct $q\in R(v)$ share a coordinate with $p$, one per coordinate. Such a pair already shares an outside neighbor, so cannot be adjacent or have a common exterior neighbor in either graph.

Let $X$ be the vertices with $d=5$, $Y$ those with $d\ge6$, and $U$ the untouched ones. Write $x,y,u$ for the sizes and $k=x+y$. The vertices of $X$ are precisely the sites of the order-five Latin squares in the equality argument.

If $v\in X$ and $p\in B(v)$, every member of $R(v)$ shares a coordinate with $p$. In the new graph the missing edge $vp$ must have a unique replacement path of length two. Its middle vertex can neither be outside the exterior (fixed contacts) nor belong to $R(v)$ (the square). Thus it lies in $C(v)\cap R(p)$, since two common edges would have formed an old triangle. This forces $p\in Y$ because $v$ and that middle vertex are adjacent and cannot share a coordinate. The same holds with the graphs exchanged. In particular **no changed edge can have a Latin square at both ends**. This alone rules out all 2,968.

For any removed edge $vp$ let $r_v=|L(v)\cap(X\cup Y)|$. We have
$$
                      r_v\ge57+\mathbf1_{d_v=5}-d_p .                \tag{1}
$$
Indeed for each untouched neighbor $z$ of $v$ the original path $p,v,z$ must be replaced via a distinct member of $R(p)$ adjacent to $z$. None of those members can share a coordinate with $v$ since they already share $z$. Distinctness follows from the exclusion of quadrilaterals. If $v\in X$, the middle vertex repairing the edge $vp$ itself accounts for one further member of $R(p)$ with no common coordinate with $v$. It is adjacent to $v$ and cannot also touch $z$. Thus $52-r_v+\mathbf1_{d_v=5}\le d_p-5$. The same argument applies to added edges.

## How the unchanged contacts constrain the squares

Put
$$
 a_p=|B(p)\cap X|,\quad b_p=|R(p)\cap X|,\quad
 H=\sum_{p\in Y}(d_p-6).
$$
Each list sums to $5x$. For any common edge $pz$, the $a_p$ low neighbors must inject into $R(z)$, each image having a common edge to a member of $X$. In detail, for $v\in B(p)\cap X$ the old path $v,p,z$ needs a replacement in the new graph. Its middle vertex cannot be a gained neighbor of $v$, since it would share an outside coordinate with $p$ as well as the neighbor $z$. So the middle vertex belongs to $C(v)\cap R(z)$. Two different $v$ cannot use the same middle vertex since they already share $p$ in the old graph. This proves the injection and also its version with the colors reversed.

In particular, $a_p>5$ or $b_p>5$ implies $C(p)\cap X=\varnothing$. If $p$ has a neighbor in $U$, then $a_p=b_p=0$. A second consequence will be decisive. Set
$$
 G=\{p:a_p>5\},\quad g=|G|,\quad
 e_v=|B(v)\cap G|\ (v\in X),\quad E=\sum_{v\in X}e_v\ge6g.
$$
For any $v\in X$ and $z\in C(v)\cap Y$, apply the reversed injection from the $b_z$ low neighbors into $B(v)$. Its images all have common edges to $X$ and hence avoid $G$. This gives
$$
                              e_v\le5-b_z.                          \tag{2}
$$

## First restrict the number of touched vertices

Suppose $D\le8159$. For every subset $T$ of the exterior we use the [variance bound](../cassidy_same_shells_20261229/TRADES.md#a-bound-using-the-variance-of-the-number-of-touched-neighbors)
$$
        \sum_v (|L(v)\cap T|-52|T|/n)^2\le64|T|(1-|T|/n).            \tag{3}
$$
Indeed on the complement of the constants the erasure identity implies $L^2+L\le56I$ as quadratic forms, giving eigenvalues between $-8$ and $7$.

For $1\le k\le2800$ repeat the previous finite inequality with (1) and the forbidden degree pair $(5,5)$. For an interval $l\le k\le h$ set $m=52h/n$, $V=64(1-l/n)$. On an edge with endpoint degrees $i,j$, the positive deviation $[r_v-m]_+$ on the $i$ side is at least
$$
              p(i,j)=[\max(i,57+\mathbf1_{i=5}-j)-m]_+ .
$$
For a chosen $\lambda\ge0$ let $K$ be the maximum of zero and
$$
            (1-\lambda p(i,j)^2)/i+(1-\lambda p(j,i)^2)/j
$$
over $5\le i\le j\le52$, $j\ge6$. Summing over removed edges, the denominators cancel vertex multiplicities. By (3) with $T=X\cup Y$ this gives $k(1-\lambda V)\le DK$. The [exact checker](checklatin.py) gives a rational $\lambda$ for each of 34 intervals covering this range with $l(1-\lambda V)>8159K$. The 39,950 cases and the boundary arithmetic below are reproduced by
`python3 -B checklatin.py | diff -u checklatin.out -`.
See [the output](checklatin.out).

## The boundary of the untouched set

We now have $u\le167$. Let $b_X,b_Y$ be the counts in the two moved classes having a neighbor in $U$, with $b=b_X+b_Y$. For $v$ counted in $b_X$, (1) forces every removed neighbor to have $d\ge7$. Such vertices supply at most $7H$ incident removed edges in total, counted with multiplicities. A vertex counted in $b_Y$ has no removed neighbor in $X$. Let $P=D-5x$ count removed edges internal to $Y$. Thus
$$
 5b_X\le7H,\qquad 6b_Y\le2P,\qquad 11D=30k+P+5H\ge30k+3b.          \tag{4}
$$
The identity follows from $2D=6k-x+H$.

For $u>0$, write $f_v=|L(v)\cap U|$ and let $r$ be its average on $U$. Every pair in $U$ is adjacent or has at most one exterior common neighbor, with the two possibilities disjoint. Therefore
$$
 \sum_v f_v^2\le52u+u(u-1)-ur.
$$
On $U$ alone the sum of squares is at least $ur^2$. Outside $U$ the sum of entries is $u(52-r)$ and only $b$ entries are nonzero. Hence
$$
 b\ge u\frac{(52-r)^2}{51+u-r-r^2}
   \ge F(u)=u\left(\frac{105^2}{205+4u}-1\right).
$$
The denominator is positive since (3) or the upper eigenvalue bound gives positive boundary. The last inequality follows by completing the square, or minimizing at $r+1/2=(51+u+1/4)/(52+1/2)$. On $7\le u\le167$, the concave function $(30(n-u)+3F(u))/11$ exceeds 8159 at both endpoints, contradicting (4).

## Sparse deficits at the common contacts

For $0\le u\le6$, we have $b\ge45u$. Choose the old and new order so that $g=|\{p:a_p>5\}|\ge|\{p:b_p>5\}|$. Put $\mu=52x/n$ and $V_X=64x(1-x/n)\le47488$. Since $a_p\le d_p$ and $a_p=0$ at the $b_Y$ boundary sites,
$$
       5x\le5(y-b_Y)+g+H .
$$
Using $x=6k-2D+H\ge1490-6u+H$ and (4), this implies
$$
                  g\ge60+170u+2H .
$$
At each $p\in G$ the old number of neighbors in $X$ equals $a_p\le6+(d_p-6)$ since no common edge leads to $X$. As $x\ge1454$ we have $\mu>25$. The total cost in (3) with $T=X$ from $G$ alone is at least $19^2g-38H$, by $(19-t)_+^2\ge19^2-38t$. This excludes $u\ge1$.

It remains to treat $u=0$. Then $\mu\ge26$, $g\ge60+9H$ and $400g-40H\le47488$. These give $H\le6$, $g\le119$ and $\mu<27$ by $5(x-y)\le g+H$. In particular the variance already used on $G$ is at least $395g$. The total deficit on the other color is bounded by
$$
       \sum_{z\in Y}[5-b_z]_+
          =5(y-x)+\sum_{z\in Y}[b_z-5]_+
          \le g+H-5(x-y)\le g-60.                                  \tag{5}
$$

For $v\in X$ put $s_v=|C(v)\cap Y|$. Its old number of neighbors in $X$ is $47-s_v$ because all five removed neighbors belong to $Y$. Thus (3) with the cost on $G$ set aside gives
$$
        \sum_{v\in X} (s_v-(47-\mu))^2\le47488-395g .
$$
Recall $E\ge6g$ and $\sum e_v^2\le5E$. Summing (2) over common contacts, using (5), and applying Cauchy–Schwarz on $X$ yields
$$
        20 E-\sqrt{5E(47488-395g)}
            \le\sum_{v\in X}e_v s_v\le52(g-60).
$$
After dividing through by $\sqrt E$, the expression $20\sqrt E-52(g-60)/\sqrt E$ increases in $E$. Taking its minimum at $6g$ and squaring gives
$$
   (68g+3120)^2\le30g(47488-395g).
$$
The left side is at least $7200^2$ for $g\ge60$, while the right side never exceeds $30\cdot47488^2/(4\cdot395)<7200^2$. This final contradiction proves $D\ge8160$.

## What the angle sees

The exact [Cassidy reading](../cassidy_concentration_20261229/RECOVERY.md) recovers the histogram of the 52 neighbor norms. If one holds a norm assignment fixed and also requires both readings to agree, each site needs equal norm histograms on its two changed lists. At a degree-five site this gives a bijection pairing old and new neighbors of equal norm, marking five cells with one in each row and column of that Latin square. The five coordinate symbols there may repeat. In particular if all five old norms are different, the mark is unique. The distance argument works even without that extra agreement. The angle alone does not prescribe a sixth independent coordinate. These inequalities constrain a comparison of two completions and leave the existence of a single one open.
