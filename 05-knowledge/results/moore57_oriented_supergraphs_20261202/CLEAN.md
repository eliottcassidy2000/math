# Reading the Moore support through cyclic triangles

**PROVED, conditional on a diameter-two Moore graph of degree 57.** Call an arc *clean* if it belongs to no directed triangle. In the order completion with exactly the graph edges backward, every order puts at least **5,005,056 of the 5,187,000 missing edges** in directed triangles. For a uniformly random order, the mean number of clean missing edges is **110.102843…**, and the mean number of clean graph edges is **$1.388\times10^{-33}$** to four significant figures. An explicit family of orders has **no clean arcs at all**. In that family, triangle multiplicities on two marked neighborhoods still recover the entire $56\times56$ array of middle vertices. These results address intrinsic triangle participation alongside the order-dependent sign convention of the [Hamiltonian-path completion](TOURNAMENT.md).

## Where a clean pair's neighbors must go

Let $u<v$ in the order. For a graph nonedge $uv$, a directed triangle through $u\to v$ arises from any one of the following vertices:

- a neighbor of $v$ alone before $u$,
- a common neighbor strictly between $u$ and $v$,
- a neighbor of $u$ alone after $v$.

These are disjoint and exhaustive by the directions on the three pairs. For a graph edge, whose arc is $v\to u$, the corresponding list consists of neighbors of $u$ alone before $u$, common nonneighbors strictly between, and neighbors of $v$ alone after $v$.

Every nonedge has exactly one common neighbor $x$. If $uv$ is clean and $x<u<v$, $x$ must be the earliest graph neighbor of $v$ and all neighbors of $u$ must precede $v$. Fix $v$ at rank $j$ and this forced $x$. For every such $u$, the $d$ sites in $\{u\}\cup (N(u)\setminus\{x\})$ precede $v$. These sets are disjoint over $u$, because $N(x)$ is independent and distinct neighbors of $x$ have no second common neighbor. They also avoid $x$. Thus this $v$ can account for at most $\max(0,\lfloor(j-2)/d\rfloor)$ clean nonedges of this type. The case $u<v<x$ is its order reverse. At $n=d^2+1$ the sum gives
$$
        \#\{\text{clean nonedges}\}
          \le 2\sum_{k=0}^{d^2-1}\lfloor k/d\rfloor=d^2(d-1).
$$
For $d=57$ this is 181,944, or about 3.51% of the nonedges. The maximum over orders is at least 3,192, since making a site a tournament source makes all its incident arcs clean. The upper bound does not assert attainment.

## Exact order averages

Represent a random order by independent uniform priorities. Given the two priorities in increasing order $a<b$, all other priorities remain independent. A nonedge has $h=d-1$ private neighbors at each endpoint and one common neighbor. The first private group must avoid the final interval of length $1-b$, the other must avoid the first interval of length $a$, and the common neighbor must avoid the middle interval. For an edge the private groups exchange roles and the middle interval must avoid all $c=n-2-2h=(d-1)^2$ common nonneighbors. Hence both probabilities are given by
$$
 P_h(c)=2\int_{0<a<b<1}(1-a)^h b^h(1-b+a)^c\,da\,db,
$$
using $c=1$ for a nonedge and $c=(d-1)^2$ for an edge. This statistic depends only on the Moore parameters, so a graph with the specified parameters has the same expectations regardless of its isomorphism type.

For an exact rational evaluation put $s=a+1-b$ and $z=a/s$, with Jacobian $s$. Then $(1-a)b=1-s+s^2z(1-z)$. Expanding the $h$th power gives
$$
 P_h(c)=2\sum_{j=0}^h {h\choose j}\,
     \mathrm B(j+1,j+1)\,\mathrm B(c+2j+2,h-j+1).
$$
Linearity of expectation gives $5,187,000P_{56}(1)$ and $92,625P_{56}(3136)$ for the missing and present edge counts. In particular the probability that *any* Moore edge is clean is less than $1.388\times10^{-33}$. [Rational evaluation and graph controls](clean_arcs.py)

## A diameter-two tournament with a triangle decoder

Choose an **ordered adjacent pair** $r,s$ of the Moore graph, and place
$$
  P=N(r)\quad\text{first},\qquad
  X=V\setminus(P\cup S)\quad\text{in the middle},\qquad
  S=N(s)\quad\text{last}.
$$
The two end sets are independent and disjoint, with $s\in P$, $r\in S$. Each $x\in X$ is adjacent to exactly one point of $P$ and one of $S$ by the unique common-neighbor property. Conversely every pair $u\in P\setminus\{s\}$, $v\in S\setminus\{r\}$ is a nonedge (an edge closes a square through the roots). Its unique common neighbor lies in $X$. These are the rows and columns of the [edge-rooted satellite grid](../moore_fixed_order_spectra_20261124/EDGE-ROOTED-GRID-AND-NATIVE-WINDOW.md).

Allow arbitrary orders inside all three sets. Every nonedge belongs to a cyclic triangle. Within $P$ a private neighbor of the earlier site lies later than both sites; within $S$ reverse the argument. For a pair in $P,X$, the late root $r$ is a private neighbor of the first site; for $X,S$ the early root $s$ is a private neighbor of the last. A nonedge across $P,S$ has its common neighbor in $X$. For $u<v$ both in $X$, $v$ has a neighbor in $P$ and $u$ has a neighbor in $S$. These two distinct witnesses cannot both be the unique common neighbor, so one is private on the required side.

Every graph edge also belongs to a cyclic triangle. An endpoint in $X$ has a private earlier neighbor in $P$ when it is the earlier endpoint, and a private later neighbor in $S$ when it is the later endpoint. Triangle-freeness guarantees the private incidence. The remaining edges cross $P,S$ and touch a root. That root has no graph neighbors in $X$ and the other endpoint has at most $d-1$ there. For $d\ge3$, $(d-1)^2>d-1$, giving a common nonneighbor strictly between. An arc in a cyclic triangle has a two-step return path. Thus the **directed diameter is two**. This construction works without assuming a maximum independent set. For each fixed ordered root edge it gives $(d!)^2((d-1)^2)!$ orders. Distinct ordered root edges give disjoint order families, because a neighborhood uniquely determines its root.

Finally put $s$ last within $P$ and $r$ first within $S$. The number of directed triangles on each boundary pair is then exact:

| Pair | Graph status | Cyclic triangle multiplicity |
|---|---|---:|
| Two different sites in the same end set | Nonedge | $d-1$ |
| Nonroot pair across the two end sets | Nonedge | $1$ |
| Root and a nonroot site across the end sets | Edge | $(d-1)(d-2)$ |
| The root pair | Edge | $(d-1)^2$ |

For a nonroot cross pair, the only candidate for an additional private early neighbor is $s$, which is later than the left endpoint. The only candidate for a private late neighbor is $r$, which is earlier than the right endpoint. Its sole cyclic triangle identifies the middle site in that row and column. On a cross spoke, precisely the $(d-1)^2-(d-1)$ common nonneighbors in $X$ contribute. The central edge uses every $X$ site. For a pair in one end set all graph neighbors lie outside that set, so exactly the $d-1$ private neighbors on the appropriate side contribute. For degree 57 the four multiplicities are **56, 1, 3,080, 3,136**.

**Arc reconstruction.** Given the marked shores and roots, the labelled cyclic triples determine the entire tournament even when the three internal orders are unknown. First recover the row $p(x)$ and column $q(x)$ of each middle vertex from the unique cross triangles. For two middle vertices $x,y$ in different rows the known path $x\to p(x)\to y$ closes precisely when $y\to x$. For two in the same row the columns differ and $y\to q(x)\to x$ closes precisely when $x\to y$. Thus one labelled triangle bit settles each middle arc after recovering the grid. At the left shore choose, for two sites, a middle vertex in the row of one of the nonroots. If its row is $u$ rather than $v$, then $v\to x\to u$ tests $u\to v$. Reverse the arrows for the right shore. All remaining arcs run between blocks with known incidence and known relative block order. Supplying the middle order now recovers the underlying graph by taking its backward middle pairs and adjoining the already known incidences. In particular, testing whether each arc belongs to *some* triangle gives the same answer everywhere, while the labelled cyclic triples distinguish every arc.

The [standalone replay](clean_arcs.py) evaluates both expectations exactly, checks the probability calculation across every pentagon order, and reconstructs the third-vertex grid at all 30 directed Petersen root edges and all seven neighbors of a specified Hoffman–Singleton root.
