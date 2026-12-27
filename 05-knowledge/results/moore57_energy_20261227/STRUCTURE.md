# Every balanced labeling loses at least 880 matching edges

**PROVED with finite integer inequalities, conditional on any perfect score.** In a degree-57 Moore graph, at **any** root, independently split each branch into two sets of 28 leaves. For every branch pair independently choose whether to preserve or reverse the signs. At least **880 of the 89,376 individual leaf edges** must disagree with these choices. This applies to every solution passing the [energy criterion](../moore57_projection_20261227/ENERGY.md), regardless of its four-star chart.

The [earlier projection bound](../../../research/moore57-fractional-projector-marked-mixing-budget.md#two-balanced-colors-in-each-branch) gives 394 individual edges. The [52-matching bound](../moore57_overlap_20261227/MATCH.md) counts whole tables containing a disagreement. Here the key additional information is which **slots** in one branch carry disagreements with several other branches. No labeling achieving the new bound, and no unconditional nonexistence argument, is known.

## Route signs and the error sets

Take the better orientation of each table, breaking ties arbitrarily. Write $s_{ij}=\pm1$ for its sign, $s_{ii}=1$, and $2e_{ij}$ for the number of disagreements. The two directions of a color error occur equally often, so $0\le e_{ij}\le14$. Set $e_{ii}=0$. Flip branch labels and their incident signs together to make every row product of $S=(s_{ij})$ positive. Indeed flipping at the branches with negative row product works because there are evenly many of them and the order is odd.

Write
$$
 n_i=\sum_j e_{ij}=14+t_i,\quad E=\sum_{i<j}e_{ij},\quad
 T=\sum_i t_i=2E-798.
$$
Suppose $E\le439$, so $T\le80$. Between distinct branches $i,j$ the 56 routes, direct and through the other branches, hit every destination once per source. For their predicted signs put
$$
 R_{ij}=s_{ij}+\sum_{k\ne i,j}s_{ik}s_{kj}.
$$
Their actual signs, given by the endpoint labels, sum to zero for each source. Averaging over sources, each step of a route changes its predicted correlation by at most $e_{ik}/14$ for the corresponding table. Consequently
$$
 |R_{ij}|\le(n_i+n_j-e_{ij})/14,\qquad
 S_i\cdot S_j=R_{ij}+s_{ij}, \tag{1}
$$
where $S_i$ denotes a row. No two rows agree since $n_i+n_j-e_{ij}\le E$. The product of predicted route signs is $s_{ij}$ by the row normalization. Hence $R_{ij}$ is $0$ modulo four for $s_{ij}=1$ and $2$ modulo four otherwise.

Let $F_j$ consist of the leaves whose edge to branch $j$ disagrees. Its size in branch $i$ is $2e_{ij}$. For a leaf $x$ write $d_x$ for its total number of disagreements and $l_{xj}$ for its number of **leaf** neighbors in $F_j$. If $x$ is in branch $i$, then
$$
 l_{xj}\equiv d_x+\mathbf1_{s_{ij}=-1}\pmod 2. \tag{2}
$$
Indeed the actual product over the 56 routes is positive since there are 28 negative endpoints. The first steps, including the direct edge, contribute $d_x$ errors. The second steps contribute $l_{xj}$. For $j=i$ the equality $l_{xi}=d_x$ follows by reversing the matchings.

Since the columns of $S$ differ, (2) implies that $F_j\triangle F_k$ sends an odd number of contacts to **each** leaf of some branch when $j\ne k$. Thus $2n_j+2n_k\ge56$ and $t_j+t_k\ge0$. Either all $t_i$ are nonnegative, or one equals $-1$ and all others are positive, since a minimum $-a$ forces $T\ge55a$.

## A bound on the number of exceptional branches

Let $o_i$ count slots with odd $d_x$ in branch $i$, and put $f_i=14-o_i/2$. These are integers since $\sum_{x\in i}d_x=2n_i$. For each $i,j$, equation (2) and the matchings give
$$
 \beta_{ij}:=\sum_{x\in i}\lfloor l_{xj}/2\rfloor
       =t_j+s_{ij}f_i-e_{ij}\ge0. \tag{3}
$$
Indeed the sum of the $l_{xj}$ is $2n_j-2e_{ij}$, of which $28-2s_{ij}f_i$ terms are odd.

Let $k$ count the zero $t_j$. If $k>0$, all $t_i\ge0$. On these $k$ columns any row with $f_i\ne0$ is constant by (3). Let $c$ be the number of constant rows there. For two of these columns the inner product is at most one by (1) and the modulo-four rule. Squaring their total column sum in Euclidean norm gives $ck^2\le57k+k(k-1)$. All the errors into these columns come from constant rows, by (3), so $14k\le14c+80$. Together these imply $k\le11$.

In particular at most 34 indices have $t_j\ge2$, and at most 17 have $t_j\ge3$. Indeed if all $t_i\ge0$, the excess over one on positive indices is at most $80-57+k$. In the case of a negative entry it is at most $80+1-56=25$. Also any distinct pair has $n_i+n_j\le64$ by the same budget, so by (1) absolute row inner products are at most five.

At most two indices have $|f_i|\ge2$. Otherwise orient three such rows by multiplying by $\operatorname{sign}(f_i)$. By (3) they agree on the at least 23 positions with $t_j\le1$. Their sum has squared norm at least $9\cdot23+34$, but at most $3\cdot57+6\cdot5$. Similarly at most one index has $|f_i|\ge3$, since two would agree after orientation on 40 positions. Take an index $q$ maximizing $|f_i|$.

## Counting pairs in a small error set

We use the following two implications, in order. Write $e=e_{qj}$ and $x_j=\sum_{i\ne q}s_{ij}f_i$.

1. If $t_j=0$, then $e\ge10$.
2. Once $|f_i|\le1$ for all $i\ne q$, any column with $t_j=1$ and $e\le5$ has $x_j\ge17-e$.

Here is the common proof. Put $t=t_j$, $n=14+t$, $m=2n=|F_j|$. Outside branch $q$ all $e_{ij}\le2$ by (3). For $t=0$ at most one can be two. If $u$ of them equal two then $F_j$ meets $k'=n-e-u+\mathbf1_{e>0}$ branches. Write
$$
 K=\sum_{i\ne q}\beta_{ij}=56t+x_j-(n-e).
$$
Count the $\binom m2$ pairs in $F_j$ by how their unique short route is realized.

* Same-branch pairs number $\binom{2e}2+n-e+4u$.
* Direct edges number at most
$$
 (t+1)(n-e-u)+\mathbf1_{t=0}+\mathbf1_{e>0}(n-e).
$$
Indeed in each occupied branch $i\ne q$ the sum of $l_{xj}$ on the $2e_{ij}$ marked slots is at most $2e_{ij}+2\beta_{ij}$. Halving gives at most $t+1$, except for one possible extra unit at $t=0$. On branch $q$ each marked slot outside it supplies at most one contact there. This counts both ends and divides by two.
* Pairs meeting at a leaf outside $q$ number at most $(2t+3)K+4\mathbf1_{t=0}$. For $t=1$ the individual counts $l$ are at most five by (3), so $\binom l2\le5\lfloor l/2\rfloor$. For $t=0$ they are at most three except in one branch of budget at most two, where switching the factor three to five costs at most four.
* Let $a=\max_{x\in q} l_{xj}\le k'$. Pairs meeting at a leaf of $q$ number at most $(n-e)\max(0,a-1)$ by summing $\binom l2$ with $\sum l=2(n-e)$.

One more bound retains the location of the largest meeting. Its $a$ marked slots lie on distinct branches. Among the $a(m-a)$ pairs crossing from these slots to the other marks, at most $m-a$ lie in a common branch and at most $m-a$ are direct, since two direct contacts to the group would form a square. None meet on branch $q$ since the group already has its unique contacts there. At any other meeting leaf at most one member of the group can occur, again by square exclusion. Therefore each such leaf contributes at most $2\lfloor l/2\rfloor$ crossing pairs. We obtain
$$
                       (a-2)(m-a)\le2K .
$$

The [integer checker](check_structure.py) takes the least $K$ allowed by these inequalities for each $u,a$, then minimizes $x_j=K-56t+n-e$. For $t=0$ and $e=0,\ldots,9$ the minimum is always above 57, impossible since $\sum_{i\ne q}|f_i|\le57$. For $t=1$ and $e=0,\ldots,5$ the six lower bounds are $17,16,15,14,13,12$. This proves both implications.

## The simultaneous contradiction

First $k\le4$. Indeed when $k>0$ every zero column costs at least ten units in row $q$, so $10k\le14+t_q$. Also $q$ cannot be a zero column and $t_q\le80-(56-k)=24+k$.

Now at most 25 indices have $t_j\ge2$. This was already shown in the negative case. Otherwise there are at most $23+k$ such indices. For $k\ge 2$ the additional cost $t_q-2\ge10k-16$ above two reduces that count to at most $39-9k$. Hence $|f_i|\le1$ outside $q$, since any two larger rows would agree after orientation on at least 32 positions, giving an absolute inner product at least seven.

There are at least $57-25-4=28$ indices with $t_j=1$. Also $n_q\le42$ by the same budgets. At most seven of the indices cost at least six in row $q$. On the remaining set $J$ of size $r\ge21$ the second implication gives
$$
                     \sum_{j\in J}x_j\ge17r-42.
$$
Compress the leaf adjacency to the 57 normalized branch sign vectors. The resulting matrix $C$ has zero diagonal and off-diagonal entries $s_{ij}(1-e_{ij}/14)$. On branch contrasts adjacency satisfies $X^2+X=56I$, so $\|I+C\|\le8$. Apply this to the vector of $f_i$ with entry $q$ zeroed, whose norm is at most $\sqrt{56}$. The difference between $S$ and $I+C$ has absolute row sum $15/14$ on $J$. Thus
$$
                  17r-42\le8\sqrt{56r}+15r/14,
$$
impossible throughout $21\le r\le57$. This proves $E\ge440$, hence at least 880 disagreeing edges as claimed.

Run `python3 -B check_structure.py` from this directory for the [finite checks](check_structure.out). They concern the integer parameters only.
