# Four matching triangles and a universal support bound

**PROVED with FINITE-EXACT comparisons, conditional on an exact score of 154,336.** At every root, on every four branches, arbitrary values modulo 71 on **any 124 of their 224 leaves** extend to either global eigenspace. The previous support argument gave [118](../moore57_six_20261227/PARALLEL.md). This improvement uses the missing pairs in the internal matchings as well as the exterior equations.

A separate conclusion concerns the four triangle returns. Call a four-set **flat** here if every one of its triangle returns is an involution. Its connected components admit an explicit description by finite abelian groups on at most 28 points, even when the full return group is highly nonabelian. Both global eigenspaces restrict with codimension at most four on a flat four-set. If its cover is connected, both restrictions are onto. If **no** root has a flat four-set, the total number of Petersen subgraphs is at most **257,400,975**. The two alternatives are necessary conditions. Neither rules out a graph.

## The missing pairs improve interpolation on arbitrary matchings

Use the [binary interpretation of exact energy](../moore57_energy_20261227/README.md) and the [dual restriction criterion](../moore57_six_20261227/DIGITS.md#interpolation-on-the-four-branches). Write $D$ for the cubic adjacency on the four branches of leaves, and $N$ for the incidence from the 2,968 exterior leaves. Failure of interpolation gives a nonzero vector $f$ on the selected slots, extended by zero, satisfying
$$
 Df=\lambda f,\qquad Nf=0,\qquad \lambda\in\{7,-8\}
$$
with $\lambda$ the **other** eigenvalue. Each branch sum vanishes. In the opposite direction any such obstruction blocks unrestricted interpolation. Each exterior row contains one slot per branch. Each slot occurs 53 times. For any two branches the omitted pairs are exactly the direct matching and the two two-step routes through the remaining selected branches.

Write $u_i$ for the four support sizes, $u=\sum_i u_i$, $a=\min_i u_i$, and $P=\sum_{i<j}u_i u_j$. Group nonzero entries by their values up to sign, with class sizes $h_j$. By the [tail and support bounds](../moore57_six_20261227/PARALLEL.md), $u\ge119$ and $h_j\le u-83$. There must be **at least four** classes. Otherwise take all 71 scalings of the at most three representatives, partitioning each coordinate of $0,\ldots,70$ into four intervals of size at most 18. A collision in at most 64 boxes gives a nonzero scaling with all magnitudes at most 17. The exterior equations then lift to integer equalities since $4\cdot17<71$. Over the reals only branch constants are in the kernel. Indeed $N^tN=56I-D-D^2$ on branch contrasts is positive definite, and branch constants have images orthogonal to those contrasts. The branch sums modulo 71 now force $f=0$.

Let $E$ count exterior rows containing exactly two active slots. They contribute opposite pairs. At a single active slot in branch $i$ the 53 rows must each meet another active slot. At most $u-u_i-1$ distinct such partners are available, because at least one active neighbor lies in $D$ by the eigenvalue equation. Hence at least $107-u+u_i$ of those rows have exactly one such partner. If this lower bound with $a$ in place of $u_i$ is positive, each occurring residue forces that many occurrences of its negative and conversely. Thus
$$
 \max(1,2(107-u+a))\le h_j\le u-83.
$$

For every slot $x$ let $d_x$ be its number of active neighbors in $D$. Among the active slots let $n_k$ count those with $d_x=k$, $k=1,2,3$. Among the inactive slots write $b_k$ for the corresponding counts. A vertex of active degree $k$ in the support cannot have all $k$ neighbors of active degree one. Otherwise $\lambda^2=k$ at that vertex, impossible modulo 71. Hence $n_1\le n_2+2n_3$. Inactive slots cannot have a single active neighbor, so
$$
 2b_2+3b_3=2n_1+n_2.
$$

The $P$ active pairs lose $(n_1+2n_2+3n_3)/2$ direct edges and $n_2+3n_3+b_2+3b_3$ two-step pairs. They are distinct by girth, and a two-step path in $D$ always joins different branches by the matching rule. In the exterior rows the difference between active incidences and active pairs is at most $E$, by counting separately rows with two, three and four hits. Moreover each of the $b_2$ missing pairs is itself an opposite pair. We get
$$
 \sum_j \lfloor h_j^2/4\rfloor \ \ge E+b_2
 \ \ge 53u-P+(5n_1+6n_2+9n_3)/2
 \ \ge 223u/4-P .
$$
The last step uses $n_1\le n_2+2n_3$.

For $119\le u\le124$ use $2P\le u^2-a^2-(u-a)^2/3$. For each $0\le a\le\lfloor u/4\rfloor$ and each possible number of classes starting at four, maximize the left side by filling from the lower bound to the upper bound one class at a time. This works by discrete convexity. The maximum surplus times 12 for these six values of $u$ is respectively $-5111,-4236,-3305,-2330,-1295,-212$. At 125 this particular bound gives positive slack. Hence any obstruction needs at least 125 slots. On 124 prescribed slots the extension counts are $71^{1605}$ for eigenvalue 7 and $71^{1396}$ for eigenvalue $-8$.

## Classifying the flat four-sets

For a fixed root the 57 neighbors index branches of 56 leaves. Each pair of branches carries a perfect matching. The product around a triangle is a derangement by girth. Its cycle type is independent of the starting point or direction. Choose four branches $0,1,2,3$ and identify the slots via the three matchings from 0. In a flat four-set the other matchings $r,s,t$ on $12,13,23$ are involutions, and so is $rst$ up to inversion and conjugacy. All four are fixed-point-free. Put $X=rs,Y=rt$. Since $r$ inverts both and $(rst)^2=1$, $XY=YX$.

On each orbit of $\langle r,s,t\rangle$, the abelian subgroup $H=\langle X,Y\rangle$ has precisely two orbits. To see this, every element of $Hr$ is conjugate by an element of $H$ to one of $r,s,t,rst$ because conjugation changes the coefficient of $r$ by a square and the four representatives cover $H/H^2$. Thus none fixes a point. In particular $r$ cannot send a point into its own $H$-orbit. On either half the effective action of $H$ is regular, with the same kernel on both halves since $r$ acts by inversion.

Write $A$ for that regular abelian quotient, additively, and still write $X,Y$ for the generators. Identify the second half with the first using $r$. The three matchings from the first half to the second are
$$
 v\mapsto v,\qquad v\mapsto v+X,\qquad v\mapsto v+Y,
$$
with the inverse maps in the reverse direction. The three quadrilateral returns are translations up to inversion by $X,Y,Y-X$. These are all nonzero by girth. Conversely each such assignment passes all internal triangle and quadrilateral tests. One orbit of $2m=2|A|$ slots corresponds to one connected component of $8m$ leaves. Consequently $m\ge3$ and the component half-sizes sum to 28. This argument uses no symmetry of the graph.

For instance the sorted orders of the three quadrilateral returns on a **connected** flat four-set must be one of
$$
 (2,14,14), (2,28,28), (4,7,28), (4,14,28),
 (7,28,28), (14,14,14), (14,28,28).
$$
On that component each return is uniform in cycle length. No flat four-set can have all three quadrilateral returns of type $(28,28)$ in cycle notation.

## The ranks on all partitions of 28

The model list is short. Use the two relations $aX=0,\ bX+cY=0$ with $ac=m$ and $0\le b<a$. Indeed take $a$ the order of $X$ and $c$ the order of $Y$ modulo $\langle X\rangle$. Reject $X,Y,Y-X=0$ individually. For every surviving model the checker forms $D$ on the $8m$ leaves. Gaussian elimination over $\mathbb F_{71}$ gives these possible **nonzero pairs** of nullities for $D-7I,D+8I$. Unlisted sizes from 3 through 28 have both nullities zero.

| $m$ | Nonzero pairs |
|---:|---|
| 5, 10 | $(2,2)$ |
| 15 | $(2,2),(0,4)$ |
| 18 | $(0,2),(2,2),(4,0)$ |
| 20 | $(2,2),(4,0)$ |
| 25 | $(2,2),(6,6)$ |

On each internal kernel the lifted bilinear form
$$
 B_\lambda(f,g)=\tilde f^t(D-\lambda I)\tilde g/71\bmod 71
$$
is nondegenerate in every one of these models, checked by elimination on its matrix in the computed kernel basis. Changing either integral lift leaves it unchanged. On global obstructions it vanishes by [the lifted quadratic test](../moore57_six_20261227/DIGITS.md#interpolation-on-the-four-branches) and polarization. Explicitly, the integer Gram identity on all slots is $N^tN=56I-D-D^2+(J_4-I_4)\otimes J_{56}$. Pair the lifts, reduce modulo $71^2$, and use the branch sums and exterior equations. Expanding at $\lambda$ leaves only $-(2\lambda+1)$ times the numerator of $B_\lambda$, with unit coefficient.

For either eigenvalue let $d_i$ be the internal nullities on the components. Thus the obstruction dimension is at most $\sum d_i/2$ by total isotropy. It is also at most the sum of the $d_i$ remaining after deleting **any** components with total half-size at most 15. Projection onto what remains is injective by the support bound, since $8\cdot15=120$. The checker lists all possible profiles of half-sizes and nullity pairs with sum of half-sizes 28, taking the better bound. The maximum is four for either restriction, eight jointly. In particular $\operatorname{rank}_{71}N\ge213$ on every flat four-set of an exact graph by the [joint rank formula](../moore57_four_20261227/FOURTEEN.md#a-joint-bound-using-only-the-exterior-rows). The connected case already gives 221, and both eigenspaces allow arbitrary prescriptions on all 224 leaves. This extends the [regular-group calculation](../moore57_four_20261227/REGULAR.md) in the involutive case.

## A price for avoiding every flat four-set

Let $F_v$ count flat four-sets at root $v$. For a triangle return $T$ let its defect be $56-|\mathrm{Fix}(T^2)|$, and write $D_v$ for the sum over branch triples at $v$. A nonflat triangle has even defect at least four. Defect four forces an odd permutation, with a 4-cycle and 26 transpositions. A flat triangle is even. Thus odd triangles cost at least four, even nonflat ones at least six.

On any four-set let $o,e$ count respectively odd and even nonflat triangles. The product of triangle signs is positive since each matching occurs twice. Thus $o=0,2,4$. For these small possibilities
$$
 \mathbf1_{o+e>0}\le o/2+e-\tfrac12\binom e2-\tfrac38oe .
$$
At each pair of branches let $a,b$ count incident triangles of those two kinds. Summing the inequality counts each triangle 54 times, and each pair of distinct triangles sharing an edge in precisely one four-set. Distribute each triangle's contribution equally to its three edges. Then
$$
 \binom{57}4-F_v
 \le\sum_{\mathrm{pairs}}\left(9a+18b-\tfrac12\binom b2-\tfrac38ab\right)
 \le\frac{177}{28}D_v+\frac{220}7\binom{57}2 .
$$
For the last inequality each summand is at most $\frac{177}{28}(4a+6b)/3+\frac{220}7$. The check on $a,b\ge0,\ a+b\le55$ has equality only at $(0,11)$ and $(55,0)$. Thus $F_v=0$ forces $D_v\ge54,554$ after rounding to even.

By the [transposition and Petersen count](../../../research/moore-petersen-completion-and-chordfree-pentagon-star.md), each transposition realizes a completed hexagon and every Petersen contributes ten such returns over all roots. Hence if $P$ counts Petersen copies,
$$
 \sum_v D_v=20(266,266,000-P).
$$
If no root has a flat four-set this costs at least 8,865,025 copies. More generally the displayed inequality at each root trades Petersen deficit against the frequency of the explicit abelian components above. A Petersen-rich exact solution must therefore pass many simultaneous tests on overlapping four-sets.

**Reproduction.** In this directory run Python 3.9 or later with assertions enabled.

~~~sh
python3 -B check_tetrahedra.py | diff -u check_tetrahedra.out -
~~~

[Checker](check_tetrahedra.py) · [Output](check_tetrahedra.out). The comparisons concern all specified local models. They neither construct an exterior completion nor exclude all nonlinear matchings.
