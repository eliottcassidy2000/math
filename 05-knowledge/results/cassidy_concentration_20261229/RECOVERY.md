# The angular readings recover all radii, but the radii cannot predict the readings

**PROVED under Moore completion.** This argument applies even if the graph has no nontrivial symmetry. Let $L$ denote both the adjacency matrix and the uncolored graph of the 53 retained branches. Label its vertices by any bijection with the 2968 nonzero integral points of squared norm at most 80. Write $n_x$ for the squared norm at vertex $x$, and set
$$
 \theta=\frac{2\pi r}{80C}=\arccos r,\qquad
 B(x)=\sum_{y\sim x}\cos(n_y\theta),\qquad r=49846957/50000000.
$$
Here $C$ is [Cassidy's calibrated constant](../cassidy_tournament_20261229/ANGLE.md). The [rational root argument](MOORE.md#from-neighbor-sums-to-at-least-102-differences) shows that a single exact real $B(x)$ determines all 80 neighbor counts. The denominator of $2r$ exceeds every possible nonzero leading coefficient of a difference of histograms. This step needs exact values.

**Recovery.** Given $L$ and the vector $B$, the complete assignment $x\mapsto n_x$ is unique. Permutations inside each shell remain invisible.

**Failure of a radial rule.** At least **11** distinct squared norms must each carry more than one value of $B$, and all such split shells together contain at least **696** vertices. If the two shells 50 and 75 are both unsplit, the lower bounds rise to **30** and **2010**. These numbers count entire split shells. No individual prediction error rate is asserted.

**Per branch.** Every retained branch carries at least three distinct $B$ values. At least 52 of the 53 carry at least four. No value occurs more than 36 times on a branch.

## An integer null vector needs 159 sites of each sign

Use the exterior-to-erased incidence matrix $N$ with 2968 rows and 224 columns. A column is a line of 53 exterior neighbors, one on each retained branch. There are four classes of 56 lines, each class a partition, one line per class at every row. Distinct lines meet at most once. The [erasure identities](../moore57_lines_20261228/COLOR.md) also follow directly from the unique common neighbor of any two nonadjacent vertices of the Moore graph.

Suppose $0\ne v\in\{0,\pm1\}^{2968}$ and $Lv=0$. Summing this last equation over each branch says the sum of $v$ outside the branch is zero. Summing over the branches first gives total zero, hence every branch sum is zero. Write $m$ for the number of positive sites, also the number of negative ones. Set $w=N^t v$. Then
$$
        Nw=56v,\qquad \|w\|_2^2=112m,\qquad |w_i|\le53 .
$$
Indeed the retained block of the full adjacency square plus adjacency is $L^2+L+NN^t$ plus the same-branch all-ones blocks. The full expression is $56I+J$. Each class of $w$ has sum zero and absolute sum at most $2m$.

Take a line $i$ with $u=|w_i|$, reversing all signs if needed to have $w_i=u$. Along its 53 sites the total absolute residual to be provided by the other three classes satisfies
$$
  u(109-2u)
   \le \sum_{x\in i}|56v_x-u|
   \le 6m.                                                        \tag{1}
$$
For the lower bound at least $u$ positive entries are required. Starting with $u$ positives and $53-u$ zeros, each extra opposite pair increases the sum by $112-2u$. For the upper bound each line in each other class can contribute at most once.

Suppose $m<159$. Every $11\le u\le42$ violates (1), since the concave quadratic has minimum 957 on those integer endpoints and $6m\le948$. Thus one can write
$$
                w=56b+e,\quad b_i\in\{0,1,-1\},\quad |e_i|\le13 .
$$
Each entry of $Ne$ is divisible by 56 and has absolute value at most $4\cdot13=52$. Therefore $Ne=0$.

The kernel of $N$ consists precisely of the vectors constant on each class whose four constants sum to zero. To see this, the diagonal blocks of $N^tN$ are $53I$. Each off-diagonal block is a binary matrix with row and column sums 53. On the mean-zero subspace it acts as minus its complement, which has norm at most 3 by Cauchy–Schwarz. Thus on the sum of the four within-class mean-zero spaces the Gram form is at least $(53-3\cdot3)I$. This subspace and the class constants are invariant, and the action of $N$ on the constants gives the stated kernel.

Consequently $e_i=c_j$ on class $j$ with $\sum c_j=0$. The class sum of $w$ gives $\sum_{i\in j} b_i=-c_j$. Since $|w_i|\le53$, a $+1$ in $b$ requires $c_j\le-3$ and a $-1$ requires $c_j\ge3$. There is no mixing of signs within a class. Each nonzero class therefore has $t_j=|c_j|\in[3,13]$ marked lines, contributing
$$
                 \sum_{i\in j}w_i^2=56t_j(56-t_j).
$$
There are at least two such classes. This implies $112m\ge2\cdot56\cdot3\cdot53$, a contradiction. We have proved $m\ge159$.

If two radius assignments give the same readings, for each squared norm their indicator difference is such a null vector or zero. The largest lattice shell through 80 has only 120 points. The difference must vanish for every shell. This even gives a finite decoding procedure, by seeking a binary solution of the prescribed size to each of the 80 neighborhood-count equations. No claim of computational efficiency is needed.

## A limit on how many readings can coincide within one branch

Let $s_i$ be the size of the shell of squared norm $i$. At one branch, summing the neighbor counts of shell $i$ over its 56 rows uses every point of the shell outside the branch exactly once. This holds because every other branch sends a perfect matching. Thus if $m$ rows have the same $B$, their common histogram satisfies
$$
             52\le\sum_i\lfloor s_i/m\rfloor .
$$
At $m=37$ the right hand side is 44, giving the multiplicity bound.

Suppose the rows split into three nonempty groups of sizes $a\le b\le c$ with constant $B$ on each group. The readings in different groups may coincide. A necessary condition for any nonnegative integer weights $u,v,w$ is
$$
  52(u+v+w)\le
   \sum_i\max_{\substack{j,k,l\ge0\\ aj+bk+cl\le s_i}}
                   (uj+vk+wl),                                     \tag{2}
$$
with integer variables in the maximum. Indeed the three common histograms have entries $j,k,l$ in that shell and each sums to 52. The [checker](recovery.py) tests all triples summing to 56 with $c\le36$, using weights $0,\ldots,11$ and the group sizes on any subset of coordinates. The only triple not rejected is $(8,12,36)$. We make no sufficiency claim for it.

If there were at most two distinct readings, we could subdivide into three constant groups including a singleton, since the largest multiplicity is at most 36. This is impossible. For exactly three readings the surviving triple would require every point of each six-point shell to be inside this very branch since the smallest group is larger than six. This is possible on at most one branch.

## Splitting of the spherical shells

Call a shell split if $B$ takes at least two values on it. The raw sizes, shown as size with multiplicity, are
$$
 6^4,\ 8^3,\ 12^3,\ 24^{18},\ 30^3,\ 32^1,\ 36^2,\ 48^{16},\
 54^1,\ 56^1,\ 72^7,\ 84^1,\ 96^7,\ 120^1.
$$
Here exponents denote repetitions. The 68 nonempty shells need not coincide with branches.

For a set $T$ of $t$ sites put $g(x)=|L(x)\cap T|$. Let $P_d(t)$ be the minimum number of ordered equal-box pairs of distinct objects when $t$ objects are placed in $d$ boxes. Balancing gives $P_d(t)=q(t-d+r)$ for $t=dq+r$ with $0\le r<d$. Then
$$
 \sum_x g(x)=52t,\qquad
 \sum_x g(x)(g(x)-1)
       \le t(t-1)-P_{53}(t)-4P_{56}(t)-\sum_{x\in T}g(x).             \tag{3}
$$
An ordered pair from $T$ contributes at most one common neighbor. Same-branch pairs, pairs on an erased line and adjacent pairs have none in $L$. These losses are disjoint, and each of the four erased classes is a partition into 56 lines. This proves (3).

First let $T$ be a single **unsplit** target shell, of size $t$. If a source shell of size $s$ is also unsplit, $g$ is constant on it. The reverse count is constant on $T$, so $g$ on the source is divisible by $d=t/\gcd(t,s)$. For integer $c\ge2$, the quantity $g(c-g)$ on these sites is thus at most
$$
         h_c(d)=\max_{j\in\mathbb Z_{\ge0}}jd(c-jd).
$$
For a split source use $h_c(1)=\lfloor c^2/4\rfloor$. Summing and applying (3) gives
$$
 \sum_{\text{split }i} s_i\big(h_c(1)-h_c(d_i)\big)
 \ \ge\ t(52c-t-51)+P_{53}(t)+4P_{56}(t)-\sum_i s_i h_c(d_i).       \tag{4}
$$
The following table divides the required gain by $h_c(1)$ for a vertex lower bound, and takes the largest individual gains first for a lower bound on the number of split shells.

| Unsplit target size $t$ | $c$ | Minimum split vertices | Minimum split shells |
|---:|---:|---:|---:|
| 30 | 3 | 915 | 11 |
| 54 | 3 | 1324 | 16 |
| 56 | 5 | 1289 | 15 |
| 84 | 5 | 1658 | 23 |
| 120 | 5 | 1723 | 25 |
| 72 | 3 | 695 | 7 |

If any of the first five sizes has an unsplit shell, the claimed unconditional bounds follow. Otherwise seven shells of total size 404 are already split. If all seven size-72 shells split as well we are done. If any is unsplit, (4) forces at least 695 split vertices, hence at least 696 by evenness. Beyond the 404 at least four more shells are needed since $3\cdot96<292$ and no remaining shell exceeds 96.

### A stronger conclusion if 50 and 75 are both unsplit

Now let $T$ be the union of those two shells, of sizes 84 and 56. These are the only sizes divisible by seven. If both are unsplit, on any other unsplit shell $g$ is divisible by seven by counting edges in each direction separately to the two targets. Consequently $g(7-g)\le0$ there, and at any split site it is at most 12. Write $U$ for the union of split shells. Using (3) with $t=140$ gives
$$
 \begin{aligned}
 12|U| &\ge \sum_{x\notin T}g(x)(7-g(x))\\
       &\ge 6\cdot52\cdot140-140\cdot139+242+896+
                  \sum_{x\in T}\big(g(x)^2-6g(x)\big)\\
       &\ge 24098.
 \end{aligned}
$$
Here $P_{53}(140)=242$, $4P_{56}(140)=896$, and $g^2-6g\ge-9$. Thus $|U|\ge2010$ by evenness. The 29 largest shells outside $T$ contain only 1974 points. At least 30 shells split.

**Boundary of the argument.** Constancy on the source determines the forward count. Divisibility also uses constancy on the target. Dropping that hypothesis would give an unjustified universal 30-shell claim. The alternatives in (4) avoid this error. None of these constraints requires a graph automorphism.

Run `python3 -B recovery.py | diff -u recovery.out -` for the [finite arithmetic](recovery.out).
