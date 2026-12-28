# One leaf, all quartet profiles and an exact cubic test

**PROVED.** The weights $e_x(Q)$ of the [exterior walk profile](../moore57_tips_20261228/WALKS.md), at a **fixed leaf** $x$ over all quartets $Q$ avoiding its branch, form an integer $3$-$(56,4,12)$ design. The ordered versions determine all the $q_x(Q)$ as well. If $s_x$ counts the triangle returns exchanging $x$ with another leaf, then
$$
 \sum_Q e_x(Q)=83160,\qquad
 \sum_Q q_x(Q)=166320+51(1540-s_x).
$$
In particular the latter sum is a multiple of 51 plus 166320, in the inclusive range from 166320 to 244860. There is an exact test on the ordered data for these profiles to come from a graph. It uses a cubic matrix congruence modulo 71 on nonedges alone. **OPEN** whether any ordered data pass it.

## Ordered data

Write $r$ for the branch containing $x$. Use the [3,080 cells of the companion argument](../moore57_exact_20261227/LOCAL.md), with the two coordinates interchanged. On the other 56 branches, indexed by $V$, let $p_a$ be the neighbor of $x$ in branch $a$. Write $(a,b)$ for the neighbor of $p_a$ in branch $b\ne a$ of $V$. These are all cells. With $W$ their adjacency, a pentagon with leaf branch sequence
$$
          r,a,b,c,d
$$
through $x$ closes exactly when $W_{ab,dc}=1$. The four labels must be distinct. The two neighbors of $x$ along the pentagon are $p_a,p_d$.

Abstract the following candidate data. On all 3,080 ordered pairs of distinct labels use a simple undirected graph $W$. At $(a,b)$ the first coordinates of its neighbors run once through $V\setminus\{a,b\}$, and so do their second coordinates. The [cell argument](../moore57_exact_20261227/LOCAL.md) gives these requirements in every graph. They mean that **any three positions** of $a,b,c,d$, filled with distinct labels, determine the last position uniquely. Reversing the four letters preserves membership. No girth or class partition is imposed on candidates.

For a four-set $Q$ put $e_x(Q)$ equal to the number of edges on cells with both coordinates in $Q$. In a graph this gives exactly the three-step paths between the marks $p_a$ inside the four branches. Every triple of labels occurs in $4\cdot6$ directed completions, counting a choice of the remaining position and an ordering. Reversal divides this by two. Thus
$$
     \sum_{Q\supset T}e_x(Q)=12\qquad (|T|=3).
$$
This also holds on abstract candidates. The pair and singleton sums are 324 and 5940 respectively. The total counts all 83,160 edges. The scalar design forgets which three positions give each completion.

A hostile example comes from a one-factorization of $K_{56}$. Take labels $\infty$ and the residues modulo 55. Factor $t$ pairs $\infty$ with $t$ and $t+i$ with $t-i$ for $1\le i\le27$. Join ordered pairs when their underlying edges are distinct members of the same factor. Each neighbor list has exactly the required projections. The graph contains triangles from any three edges in a factor, so the design conditions cannot force completion.

## Exact test on the ordered data

Let $A,B$ be the $3080$ by $56$ indicator matrices for the first and second coordinate. All $J$'s below are all-ones matrices of the required size. A candidate comes from a degree-57 Moore graph if and only if on every **distinct nonadjacent** pair of cells
$$
   (W^3+2W^2)_{uv}\equiv (52J+AB^t+BA^t)_{uv}\pmod{71}.        \tag{1}
$$
In that event the missing 55 classes, each of size 56, are unique up to naming and recover the graph.

Set
$$
 R=56I+J-AA^t-BB^t-W^2-W.
$$
In a graph give each cell the color of its unique neighbor in branch $r$, one of the 55 leaves other than $x$. Each color appears once in each first and second coordinate, by girth and the matchings. The matrix $R$ is the indicator of equal color, including the diagonal. Indeed the possible routes between distinct cells of length at most two are a direct edge, a cell midpoint, the common mark at equal first coordinate, the common parent at equal second coordinate or a common color. Exactly one exists. Each cell sees each other color once and its own color never, by girth and the degree. This gives $(W+I)R=J$.

For every candidate the identities
$$
 WA=WB=J-A-B,\quad A^tA=B^tB=55I,\quad A^tB=J-I
$$
imply $RA=RB=J$ and $R\mathbf 1=56\mathbf 1$. Moreover $(W+I)R=J$ is equivalent to
$$
 W^3+2W^2=55W+56I+52J+AB^t+BA^t.                         \tag{2}
$$
This proves necessity. Conversely (1) implies the left side of (2) dominates the right entrywise. On distinct nonedges the target is between 52 and 54, less than 71. On edges at least $2\cdot54-1=107$ three-step walks follow by inserting a reversal at one end or the other. On the diagonal the twice-counted two-step walks already give 108. Both sides have identical row sums. Thus (2) holds exactly.

Now
$$
 R^2=56R+56J-J-J-W(W+I)R=56R.
$$
The diagonal of $R$ is one. Each integral row has sum and squared norm both 56, so it is binary. Adjacent ones in the relation mean equal rows, since those rows have inner product 56. This gives the 55 classes, each a transversal of both coordinates by $RA=RB=J$.

Rebuild the root and its 57 neighbors. In branch $r$ put $x$ and the 55 colors. In branch $b\in V$ put $p_b$ and all $(a,b)$. Use the matching edges $x p_b$, those from $p_a$ to $(a,b)$, those from colors to their cells and the edges of $W$. Every branch pair carries a perfect matching. Two distinct cells have exactly one route of length one or two by the identity defining $R$. Hence there is no triangle or square containing two or more cells. A short cycle meeting the rooted tree above the leaves is already excluded by the matching property. In the leaf graph, deleting the cells leaves a star and isolated vertices. A cell has just one mark and one color as neighbors outside the cells, disconnected there. This excludes the remaining short cycles. The resulting 57-regular graph has $57^2+1$ vertices and girth at least five, so the radius-two balls cover the whole graph.

### The two roots and one additional eigenvalue

On the simultaneous kernel of $A^t,B^t$ the congruence obtained from (2) is
$$
 (W+I)(W-7I)(W+8I)=0.
$$
It becomes $(U-8I)(U-14I)(U-56I)=0$ under $U=54W+62I$ modulo 71. The extra root $8$ records the 54 color contrasts. Indeed $R$ is the color Gram matrix and $(W+I)R=J$. The eigenvalues on the simultaneous kernel are $-1,7,-8$ of multiplicities $54,1562,1353$. To see this, the complementary coordinate subspace has eigenvalues 54 on constants, $-2,0$ respectively on $(A+B)w,(A-B)w$ for $\sum w_i=0$. Each of these last spaces has dimension 55, since the Gram scalars are 108 and 112. On the kernel $R=56I-W^2-W$ has rank 54. Trace zero on the whole graph now gives the multiplicities. They hold also modulo 71 by distinctness of the reduced eigenvalues and reduction of the integer characteristic polynomial.

Conversely the cubic on that kernel modulo 71 suffices for (1). The displayed Gram scalars and the total cell count are units there, so the complement splits off. On the complement (2) holds automatically by $RA=RB=J$ and the row sums. Multiplicities alone are not used to assert the cubic.

## Computing the other quartet weight

For a quartet $Q$, let $m_{fc}$ count neighbors of $(f,c)$ whose two coordinates belong to $Q$. In a completed graph
$$
 q_x(Q)=\sum_{c\in Q}\sum_{f\ne c}\binom{m_{fc}}2 .
$$
Here $f$ runs over **all** other labels. A length-four nonbacktracking path between marks has the shape
$$
 p_a,\ (a,b),\ (f,c),\ (e,d),\ p_e.
$$
Its midpoint cannot be a mark since each cell meets only one mark. The matching rule gives $a\ne e$ and $b\ne d$. Conversely two indicated neighbors of a midpoint yield such a path. The two pairs of coordinates use disjoint labels from $\{f,c\}$. To lie in $Q$ one needs $a=d$ or $b=e$, possibly both.

Count first with a designated equality $a=d$. Choose $c,a,b$ in order, all distinct. The neighbor of $(a,b)$ with second coordinate $c$ is unique, say $(f,c)$. Its neighbor with second coordinate $a$ is unique, say $(e,a)$. This gives all designated paths exactly once, using reversal to put the designated equality first. With both equalities there are two designations, otherwise just one. Hence there are $56\cdot55\cdot54=166320$ designated paths. If $D_x$ counts undirected paths with both equalities, then $166320-2D_x$ undirected paths use four labels and $D_x$ use three. The latter each enter 53 quartets. This proves the asserted sum with $D_x$ in place of $1540-s_x$.

Finally such a double equality is a path through a common cell neighbor of $(a,b),(b,a)$. These two are nonadjacent, with both coordinates different. They have exactly one such common neighbor unless their colors agree. Equal color means that the triangle return from $r$ via $a,b$ exchanges $x$ with that color, since the forward and reverse returns from $x$ reach the same other leaf. Therefore
$$
        D_x=\binom{56}2-s_x,\qquad
        s_x=\sum_{\{a,b\}} R_{ab,ba}.
$$
All the data in this test concern one ordered family of pentagons. The scalar quartet sums alone do not supply that family.

**Reproduction.** Run `python3 -B check_w.py | diff -u check_w.out -` for the [finite controls](check_w.out). The scaled test uses degree seven with six labels, checking the formulas against direct marked walks and actual colors. It also exhibits an ordered family satisfying the design condition while failing the cubic.
