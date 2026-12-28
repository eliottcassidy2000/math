# Two forbidden induced graphs suffice

**PROVED.** Use 53 branches of 56 leaves with one reciprocal matching per pair of branches, and assume the leaf graph $L$ has girth at least five. Join leaves in different branches by $M$ if no direct or two-step route in $L$ connects them. The exterior admits a Moore completion **if and only if** $M$ avoids both of the following induced configurations.

* A five-tip star with at least three tips in the same branch.
* A complete graph on 15 vertices with a single edge removed.

This eliminates the 57 common-neighbor ceiling from the [previous local criterion](../moore57_lines_20261228/STARS.md). In the second configuration it is enough to check that for **each nonedge** the common neighbors contain no 13-clique. Larger common neighborhoods are allowed. The obstruction list is local and does not settle existence of a passing exterior.

Necessity follows from the four lines through each point in a completion. They partition its neighborhood, and any nonadjacent pair has at most 12 common neighbors by choosing different classes for the two lines reaching a common neighbor. Sufficiency uses an integer estimate from $L$ that is absent for a generic system of four-regular relations.

## The density identity

Fix a center $x$. Work with $H=M(x)$, whose 208 points lie in 52 groups of size four. Write $m_v=|L(v)\cap H|$ and $\lambda(x,y)=|M(x)\cap M(y)|$ on edges. Even before either forbidden configuration is excluded, the following identity holds.
$$
\sum_{y\in H} (\lambda(x,y)-51)
 +\sum_{v\in H}(m_v-3)^2
 +\sum_{v\notin H\cup\{x\}\cup L(x)}(m_v-3)(m_v-4)=1284.                \tag{1}
$$
In fact $M=52I+J-I_{53}\otimes J_{56}-L^2-L$ by counting short routes. Apply the quadratic form to the indicator of $H$. The resulting sum of degrees in $H$ is
$$
 52\cdot208+208^2-52\cdot16-\sum_v m_v^2-\sum_{v\in H}m_v.
$$
Now $m_v=0$ at $x$ and all its $L$-neighbors by the definition of $H$, and $\sum_v m_v=52\cdot208$. Expanding gives (1). Both square-cost terms are nonnegative by integrality. Thus the mean edge codegree incident to any center is at most $57+9/52$.

## The four initial cliques

Assume both obstructions absent. Every point $y\in H$ has a contact in every other group, since otherwise those four points together with $y$ would be five independent tips. In a group $C$, say $y$ selects $c\in C$ if $c$ is its unique contact there, with $c$ also selecting itself. Selectors of a point form a clique since two nonadjacent outside selectors together with the other three members of $C$ would be five independent tips.

Write $\delta_C$ for the sum over points outside $C$ in $H$ of their numbers of contacts in $C$ minus one per point. Equivalently it is the sum of $\lambda(x,y)-51$ over $y\in C$. Hence the minimum $D$ of $\delta_C$ is at most $\lfloor1284/52\rfloor=24$.

Choose a minimizing group and take its four selector cliques. They leave at most $D$ points uncovered, since an uncovered point has at least two contacts in the chosen group. Enlarge these disjoint cliques one point at a time whenever an uncovered point is adjacent to an entire clique. Denote the four resulting cliques by $G_i$, their sizes by $52-b_i$, and the remaining set by $T$ of size $b=\sum_i b_i\le D$. At most $24-b$ points were added. Two original selectors of different labels each miss the base point of the other label.

Here is where the second forbidden configuration matters. A point in $H$ missing a member of a clique $G_i$ and outside $G_i$ can have at most 11 neighbors there. Indeed the missed member and that point already share $x$, which together with any 12 common points on $G_i$ would be the forbidden 13-clique. In particular each $y\in T$ contacts at most 11 members of each $G_i$. If $T$ is nonempty, this implies
$$
  8\le b\le24,\qquad
  51\le\deg_H(y)\le44+b-1.
$$
To see the strength of this step, excluding a complete graph on **ten** vertices with one edge removed would already give at most six contacts per clique and $b\ge28$, impossible.

## Counting unique selections by the remaining points

Suppose $b>0$. Call the $d$ groups meeting $T$ dirty and the other $52-d$ clean. A clean group $C$ has one member $c_i$ of each $G_i$. Write $u_{Ci}$ for the number of points of $T$ selecting $c_i$. Every point of $T$ spends at most $b-8$ excess contacts in all groups, so makes at least $60-b-d$ unique selections in clean groups. Moreover any given label can be chosen at most eleven times by that point. Thus
$$
 U=\sum_{C,i}u_{Ci}\ge b(60-b-d),\qquad \sum_C u_{Ci}\le11b.
$$
All sums here run over clean groups. If $u_{Ci}>0$, fix one such selector $y$. At least $41-b_i$ points of $G_i$ miss $y$. Each contacts $c_i$ but cannot select it, so each makes a multiple contact in $C$. Each remaining point in $T$ not making a unique selection also spends at least one. Therefore
$$
 \begin{aligned}
 \sum_{C\ \mathrm{clean}} \delta_C
 &\ge (52-d)b+\sum_{C,i}((41-b_i)[u_{Ci}>0]-u_{Ci})\\
 &\ge (52-d)b+(41-b)U/b-11b\\
 &\ge (52-d)b+(41-b)(60-b-d)-11b.                       \tag{2}
 \end{aligned}
$$
For the middle inequality use $[u_{Ci}>0]\ge u_{Ci}/b$ and $\sum_i b_i=b$.

## A group with just one remaining point

At least $2d-b$ dirty groups have exactly one point of $T$. Discard groups with any point added in the enlargement step. At least $\max(0,2d-24)$ groups remain. For each such $C$, write $y$ for the one remaining point, $i$ for the label absent there and $c_j$ for its three original selectors of the other labels.

We claim $\delta_C\ge58-b$. First $y$ contacts at least $52-b$ members of the four cliques, of which at most eleven are in $G_i$. Each of its at least $41-b$ contacts in the other cliques costs one excess, since such a point already contacts its own $c_j$.

At least $41-b_i-(24-b)$ original points of $G_i$ miss $y$. Each either makes a multiple contact in $C$ or selects one $c_j$. Let $r_j$ count the latter points choosing $c_j$. We have $r_j\le11$ since $c_j$ misses the original base point of $G_i$. If $r_j>0$, one of these original points selecting $c_j$ misses the base point of $G_j$. Hence it meets at most eleven members of $G_j$. At least $41-b_j$ members of $G_j$ then miss that selector and so make multiple contacts in $C$. At most eleven of these have already been counted through their contact with $y$. This adds at least $30-b_j$ excess contacts for that $j$.

Combining the disjoint charges gives
$$
 \begin{aligned}
 \delta_C&\ge 41-b+41-b_i-(24-b)
               +\sum_{j:r_j>0}(30-b_j-r_j)\\
          &\ge 58-b_i-\sum_{j\ne i}b_j=58-b.
 \end{aligned}
$$
Even the other dirty groups contribute $D\ge b$. Adding (2) now forces
$$
 1284\ge52b+(41-b)(60-b-d)-11b+\max(0,2d-24)(58-2b).
$$
For $d\le12$ the right side decreases with $d$, and for $d\ge12$ it increases since the slope is $75-3b>0$. At $d=12$ it equals $b^2-48b+1968\ge1392$. This contradiction proves $T$ empty.

## Joining the local partitions

Every center now lies in four 53-cliques partitioning its neighborhood away from the center. Any other 53-clique through the same center must be one of these. Otherwise it uses at most eleven points in each part by the 13-clique obstruction, too few for its 52 points away from the center. Therefore each edge lies in a unique 53-clique. This is the required edge partition, and [uncolored recovery](../moore57_lines_20261228/COLOR.md) gives the four classes and the full Moore graph.

The argument isolates two possible failures of star-free local assembly. Unassigned points would consume more excess than allowed by the integer density identity. Competing large cliques would force the missing-edge configuration. The question whether the latter is automatically absent under just the star condition is open here.
