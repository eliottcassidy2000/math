# Each companion moves on at least 3,014 elementary pentagons

**PROVED conditional on a perfect binary score, with finite integer inequalities.** At any root choose a leaf $x$ and any other leaf $y$ in its branch. Among the **83,160** simple unoriented pentagons through $x$ entirely on leaves, at least **3,014** have a branch sequence whose matching permutation moves $y$. This holds simultaneously for all 55 choices of $y$. In particular there are at least **165,770** moved-companion incidences through $x$. A level-11 labeling of the companions can be arbitrary.

The [generation argument](../moore57_eleven_20261227/PENTAGONS.md) gives a lower bound of 20 by deletion for a fixed companion. The [partition result](../moore57_nonlinear_20261227/LOCAL.md) concerns a different observable. A permutation moving $y$ could preserve every part of a partition. The new estimate uses the two actual charts centered at $x$ and $y$. It applies to every solution of the [exact score problem](../moore57_energy_20261227/README.md). Existence of such a solution remains **OPEN**.

## Two charts, one set of cells

Number the branch containing $x,y$ by 0. Use the matchings from 0 to give all other branches the same 56 labels. Keep the graph on branches 1 through 56 only. For a starting label $x$, write $p_i$ for its copy in branch $i$. In branch $i$ label the remaining vertices $(i,j)$, $j\ne i$, by their unique neighbor $p_j$. Indeed the direct and two-step routes from $x$ to branch $i$ hit each slot once. The analogous construction for $y$ uses the same names.

In either chart the 3,080 cells $(i,j)$ induce a 54-regular graph. Each has one neighbor among the $p_j$ and one further neighbor in the omitted branch. The 54 cell neighbors of $(i,j)$ have distinct first coordinates, exactly those other than $i,j$. Their second coordinates also run through those other than $i,j$. Repetition of $j$ gives a triangle and repetition of a second coordinate among neighbors gives a square. A contact with second coordinate $i$ would give a second two-step path to $p_i$, since the two vertices of branch $i$ already share their parent.

Let $G,H$ be the two cell graphs. Each edge of $G$ closes one pentagon through $x$, using both tree paths, and these are all the pentagons in question. Traversing its branch sequence from $y$ closes precisely if the same cell edge occurs in $H$. Thus the desired count is $D=|E(G)\setminus E(H)|$.

The case $G=H$ is impossible. The permutations identifying the two charts would intertwine every matching between branches 1 through 56, including on the named $p_i$. Summing the direct and two-step transports between branches $i,j$ avoiding 0 gives $J-I$ in the original labels. This commutes with permutations and is invertible over the reals, forcing all identifying permutations to be the same. That common permutation commutes with all branch matchings, including the identities to 0, and sends $x$ to $y$. This contradicts [triviality of the centralizer](../moore57_overlap_20261227/MOVING.md#1-a-permutation-cannot-commute-on-all-but-55-matchings).

## Changing an edge has two costs

On cells let $d_v$ count deleted edges at $v$, equivalently added edges there. Set $W=\{v:d_v>0\}$, $m=|W|$ and $r_v=|N_G(v)\cap W|$. This last count is unchanged in $H$. The sets of deleted and added neighbors have identical first-coordinate projections and identical second-coordinate projections. Hence $d_v\ne1$. If $d_v=2$, the two deleted neighbors are opposite corners of a rectangle in the coordinate grid and the two added ones are the other corners.

For each deleted edge $uv$ we claim
$$
                     d_u+r_v\ge55. \tag{1}
$$
Work temporarily on all 56 retained branches, including the named $p_i$, which are unchanged. Of the 55 retained neighbors of $v$, exactly $55-r_v$ lie outside $W$. For each such neighbor $w$, the old path $u,v,w$ joins different branches, and $u,w$ remain nonadjacent. In the new chart their midpoint may lie in branch 0 for **at most one** such $w$. Indeed the $w$ remain neighbors of $v$, and those neighbors have distinct labels in the new chart by square exclusion through branch 0. Only the label of $u$ can use that omitted midpoint. Otherwise a new midpoint must be an added neighbor of $u$, because $w$ is untouched. The replacement in the branch of $v$ cannot serve, since $w$ already meets $v$ there. Each of the other $d_u-1$ possibilities serves at most once, by square exclusion. This proves (1). Reversing the charts gives (1) for added edges too.

The [aligned distance proof](../moore57_energy_20261227/NORMS.md) charges removed edges in a similar manner on the full tree. Here we allow the missing route through 0 and do **no** subsequent relabeling. The second coordinate, fixed by the two stars, supplies the rectangle constraint.

## High degrees and the rectangle bound

For each $s$ bound the number of vertices in $W$ with $r_v\ge s$ by $T_s$. Start with $m$, set $T_{55}=0$, and use the following necessary inequalities on the actual count $h$:
$$
 sh-\binom h2\le m,\qquad s^2 h\le m(s-1+h).
$$
The second applies for $h>0$. Choose $s$ active neighbors for each such vertex. Two lists have at most one common element. The union bound gives the first inequality, and Cauchy–Schwarz on the multiplicities gives the second.

For $3080s>54m$ also use
$$
 h\le\frac{3080V}{V+(3080s-54m)^2},\qquad V=64m(3080-m).
$$
Indeed $G$ has norm at most eight on contrasts, by extending by zero and bounding the quadratic form with the two nonconstant Moore eigenvalues $7,-8$. Thus the population variance of $|N_G(v)\cap W|$ over **all** cells is at most $V/3080^2$. Apply the one-sided variance inequality at threshold $s$, or minimize the variance by making each of the two groups constant.

Let $h$ now be the actual count at threshold 53 and $L$ the number of pairs of these $h$ cells sharing either coordinate. Such pairs have no common cell neighbor, since they already share a parent or a $p_j$. The list union bound improves to
$$
                 L\le \binom h2-53h+m .
$$
Every vertex with $d=2$ supplies a distinct diagonal pair of a rectangle on these $h$ cells by (1) in both directions. Distinctness follows from square exclusion in $G$. If $h\le100$, there are at most $5L$ such diagonal pairs. Indeed, for one cell let $a,b$ count other cells among the $h$ in its row and column respectively. It has at most $ab$ possible opposite corners and at most $h$. If $a+b\le20$ then $ab\le5(a+b)$, and otherwise $h\le5(a+b)$. Summing and dividing by two proves the bound.

Consequently, for $T_{53}\le100$ an upper bound $U_2$ for the number with $d=2$ is
$$
 \min\left(m,\max_{0\le h\le T_{53}}
  \min\left(\binom h2,5\left(\binom h2-53h+m\right)\right)\right).
$$
For larger $T_{53}$ use $\min(m,\binom{T_{53}}2)$.

## The finite degree inequalities

Put $U_0=U_1=0$ and $M_2=U_2$. For $3\le q\le54$ put
$$
 M_q=\binom{T_{55-q}}2,\qquad
 U_q=U_{q-1}+\frac{M_q-M_{q-1}}{\binom q2}.
$$
If $n_j$ counts vertices with $d=j$, then $\sum_{j=2}^q\binom j2 n_j\le M_q$ by (1) and the fact that two deleted neighbors determine the vertex uniquely. Thus $\sum_{j=2}^q n_j\le U_q$ by summation by parts, since the weights $1/\binom j2$ decrease.

For every occurring $d=i$ we need $T_i>0$ and $T_{55-i}\ge i$. For each $q$ let $r$ be the first $i>q$ through 54 passing the latter test, or 55 if none. Require $m\le U_q+T_r$.

For odd $q\ge3$, outside the high set at threshold $55-q$ charge each active vertex $v$ at least $\min(2d_v,q+1)$ deleted incidences. When $d_v\le q$, charge both ends of all its deleted edges, which lead into the high set by (1). Otherwise charge only its own ends. No incidence is charged twice. Summing in layers gives
$$
 D\ge\sum_{i=0}^{(q-1)/2}\max(0,m-T_{55-q}-U_i).
$$
Finally, writing $b=2D-2m$, at most $b$ active vertices have $d>2$, and together they see at most $3b$ deleted incidences. Every active vertex with $d=2$ and $r<53$ has both its deleted neighbors in that higher-$d$ set by (1). Hence $m-T_{53}\le b+3b/2$, or $D\ge m+(m-T_{53})/5$.

Run `python3 -B check_local.py` here. The [checker](check_local.py) tests all 3,080 possible positive support sizes using integers and rational arithmetic. The [output](check_local.out) excludes 1,049 sizes by the degree and occupancy tests and gives a minimum lower bound of 3,014 for the rest. No assertion of attainability is made.
