# A semidefinite threshold with a full unit of slack

**PROVED.** Take the candidate $W$, the coordinate indicators $A,B$ and
$$
 R=56I+J-AA^t-BB^t-W^2-W
$$
of [the one-leaf test](W.md). In this note $H=I+R$. The following conditions are equivalent.

1. The ordered data come from a degree-57 Moore graph.
2. $H$ is positive semidefinite over the reals, or equivalently $\lambda_{\min}(R)\ge-1$.
3. On the simultaneous kernel of $A^t,B^t$, each real eigenvalue $\theta$ of $W$ satisfies
   $$
             \frac{-1-\sqrt{229}}2 \le\theta\le\frac{-1+\sqrt{229}}2 .
   $$

In particular a failing candidate must have an eigenvalue strictly beyond that interval. This is a sufficient threshold. Whether any candidate passes it is **OPEN**.

The graph gives $R$ equal to the Gram matrix of the color indicators, hence condition 2. On the joint kernel the eigenvalues of $H$ are $57-\theta^2-\theta$. On constants $H$ has eigenvalue 57, and on the remaining coordinate space it acts by 1, by $HA=J+A$ and $HB=J+B$. This gives equivalence of 2 and 3. It remains to recover a graph from 2.

## Integral vectors of squared norm two

Use $H$ as a Gram matrix of real vectors $v_z$, one per cell $z$. Its diagonal is two and every entry is integral. Work in each connected component of the nonzero off-diagonal entries. Every first label occurs in the component. Otherwise $HA=J+A$ fails there in the missing column. The same identity implies rank at least 56 on the component, since restricting the product to one row of each label gives $I_{56}+J_{56}$.

Here is a short derivation of the part of the simply laced root classification needed here. In the span of this component consider all integral combinations of the vectors of squared norm two, meaning all lattice vectors whose squared norm is two. This is a finite set. Indeed inner products against a fixed basis of original vectors are bounded integers and determine the vector. Choose a linear functional separating these roots from zero and call roots with positive value positive. Split any positive root which is a sum of two positives until the summands admit no further splitting. This terminates by strict decrease among finitely many positive values. Call the unsplittable roots simple.

Two distinct simple roots have inner product $0$ or $-1$. A positive inner product would have to be 1, and then their difference has squared norm two, contradicting simplicity of the one with larger functional value. The simple roots are linearly independent. A dependence with coefficients of both signs would give the same nonzero vector as two positive combinations on disjoint sets, with nonpositive inner product. A positive dependence is impossible by the functional. Thus their Gram matrix is $2I$ minus the adjacency of a graph. The graph is connected, because different components are orthogonal and every lattice vector has even squared norm. Each original root is supported on just one component, and the original vectors are connected and spanning.

Positive definiteness excludes a cycle by taking ones on its vertices. It excludes a vertex of degree at least four by taking weight two there and one on four neighbors. It also excludes two trivalent vertices, by taking weight two on the joining path and one on two arms at each end. In each case the quadratic form would be at most zero. The only remaining shapes are a path and a tree with one trivalent vertex. In the latter case write $a\le b\le c$ for the numbers of vertices in the three arms. Positivity requires
$$
           (a+1)^{-1}+(b+1)^{-1}+(c+1)^{-1}>1.
$$
Indeed set the center to one and interpolate linearly to zero one step beyond each tip. The quadratic form is the sum of the three reciprocal lengths minus one. Thus $a=1$ and either $b=1$ or $b=2,c\le4$. The latter has rank at most eight, already excluded.

A path of rank $m$ is realized by the successive differences of $m+1$ coordinate vectors. A tree with arms $1,1,m-3$ is realized by the successive differences of $m$ coordinate vectors together with $e_{m-1}+e_m$. These lists have the required Gram matrix. All original vectors are integral combinations of the simple roots, hence in these coordinates they have the form
$$
                    v_z=\pm e_i\pm e_j,\qquad i\ne j.
$$
This argument allows dependencies among the original vectors, including at the endpoint $\lambda_{\min}(R)=-1$.

## Two colorings force consistent signs

Regard each vector as an edge between its two coordinate positions, marked with its two signs and with the two cell labels. There are no parallel edges. Two parallel vectors would be congruent modulo two, so their rows of $H$ and hence their rows of both $HA=J+A$ and $HB=J+B$ would agree modulo two. This gives identical ordered labels.

Distinct cells with the same first label are orthogonal. They are nonadjacent in $W$ with no common neighbor by the coordinate rules. The same holds for the second label. Consequently at any position the incident edges have distinct first labels and distinct second labels.

Fix an edge $z=ij$ of first label $a$. For each label $b\ne a$, the sum of its inner products with all vectors of first label $b$ is one by $HA=J+A$. There is at most one such edge at each endpoint, each contributing either $1$ or $-1$. Exactly one endpoint must have such an edge, and the signs there must agree. This proves consistency of all incident signs. Reverse coordinate signs as needed. All vectors are now $e_i+e_j$.

Write $S_i$ for the set of incident first labels at position $i$. For each edge $ij$ of label $a$,
$$
                   S_i\cap S_j=\{a\},\qquad S_i\cup S_j=V .
$$
In particular the degrees at the two ends sum to 57. The connected graph is bipartite with degrees $d,57-d$ for some $1\le d\le28$. Exactly the same conclusions about the label sets hold for the second labels.

## A covering of two consecutive Boolean levels

Map every position $i$ of degree $d$ to $S_i$, and every position $j$ of degree $57-d$ to $V\setminus S_j$. These are sets of size $d$ and $d-1$, respectively. Each edge corresponds to deleting its first label from the larger set. At each position the map gives a bijection of its incident edges with **all** possible deletions or additions. The incidence graph on these two subset levels is connected, since one-element exchanges connect all $d$-sets. Thus the image contains every edge of that graph.

This costs at least $d\binom{56}d$ cells. Already $d=3$ exceeds the total 3,080 and the expression is increasing through 28. At $d=2$ the cost is exactly 3,080, so the map is bijective. The underlying graph is a subdivision of $K_{56}$. Its 56 high-degree positions miss one first label each, all different. They also miss one second label each, again all different by the same covering argument.

Name the high-degree positions by their missing first labels, and let $h(i)$ be the missing second label at position $i$. On the path from $i$ through the subdivision vertex to $j$, the edge incident to $i$ has first label $j$ and second label $h(j)$. Holding $j$ fixed repeats the identical cell for all 55 other positions, impossible.

Thus every component has $d=1$ and is a star of 56 edges. Its edge vectors have pairwise inner product one, so $R$ is a sum of 55 disjoint all-ones blocks of size 56. Every block is a transversal in both cell coordinates. Attach the corresponding colors as in [the reconstruction](W.md). The identity defining $R$ gives exactly one direct or two-step route between distinct cells and the resulting graph is Moore.

The first label alone would permit the subdivided complete graph in the covering calculation. The second coordinate removes precisely this equality case. The argument uses integral Gram entries throughout and does not apply to arbitrary real relaxations of the data.
