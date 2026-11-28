# Joining the order-55 and order-56 Latin charts

## What each earlier chart records

- The [reciprocal Latin-square construction](../moore57_thirteen_20261125/LATIN.md) fixes a root and normalizes all matchings to an anchor branch to the identity. An order-56 endpoint board lists the direct route and all routes through one intervening branch. Reciprocity glues opposite rows, and the remaining pair-composition Latin tests are essential.
- The [marked edge-grid work](../moore57_coupled_latin_matrices_20261126/README.md) uses completed stars to give jointly constrained Latin tags, not independently fillable marginals. Its order-56 arrays record joint contact support; the [square-sum rails](../prime25_square_rails_moore_20261126/README.md) constrain which physical edge sets can fill an entire row.
- The [order-55 pentagon construction](../moore_order55_closure_squares_20261128/README.md) fixes one source sheet as well as two endpoint branches. It orders the *other branches*, not sheets. The relation below makes precise how these different alphabets determine the same physical contacts.

## A contact dictionary and exact inverse seam

Work in degree $d$, with $m=d-1$ sheets in each branch. Fix the anchor $a$, a different endpoint $d'$ and let $U$ be the $m-1$ other branches. Normalize the anchor's matchings to identity. Write $D_i=\pi_{i,d'}$ for $i\in U$; the endpoint board has these rows plus the direct identity row. At input $x$ its outputs $x$ and $D_i(x)$ are all distinct. In the order-$(m-1)$ square $L_x$ write $L_x(i,b)=c$ when the route from $x$ through branches $b,c$ reaches $D_i(x)$ in $d'$. Add $L_x(i,i)=i$ on the diagonal.

For $b\ne c$ in $U$, take the unique $i$ satisfying $L_x(i,b)=c$. The actual contact lands at
$$
y=\pi_{bc}(x)=D_c^{-1}\bigl(D_i(x)\bigr).
$$
Thus one order-$m$ board and all $m$ order-$(m-1)$ squares determine every matching. For a physical chart, the index $j$ on the reverse contact must satisfy
$$
L_y(j,c)=b,\qquad D_j(y)=D_b(x).
$$
The second equation is not just abstract transposition of a Latin symbol. The reverse cell uses the transported *sheet* $y$ and a generally different return branch $j$. For candidate arrays, require the reverse test at every cell; this makes the recovered maps reciprocal bijections (a left inverse between finite sets of equal size suffices). The array Latin rules give the whole anchor star: for given $x,c$, as $b$ varies over $U\setminus\{c\}$ the corresponding $i$ ranges over $U\setminus\{c\}$, so the route outputs in $c$ are $D_c^{-1}(D_i(x))$. The direct route gives $x$, and the route through $d'$ gives $D_c^{-1}(x)$; together these exhaust the sheets. The remaining endpoint-pair Latin tests still must pass. This is a parameterization of the anchor-star phase, not a claim that satisfying the inverse seam already completes the graph.

With the endpoint board fixed, the dictionary is also an exact distance formula. Comparing two charts, count the cells where $L_x$ differs for each $x$. In a given column $b$, the changed output symbols $c$ are exactly those with a different row index $i$; the count is the same whether one compares a permutation or its inverse. By injectivity of the $D_i(x)$, this counts the changed physical contacts out of sheet $x$ in branch $b$. The sum over sheets is precisely **twice** the number of deleted undirected matching edges, not the total of deleted plus inserted. The replay checks the forward and reverse dictionary on 252,000 physical contacts in 12,600 Hoffman–Singleton squares.

## A lower bound for any exact repair respecting frozen stars

Consider two different full Moore completions on the same labelled rooted branches with the anchor matchings fixed to identity. Suppose an additional $s$ full branch stars are frozen (all matchings incident to those branches agree). Let $S$ be the set of physical vertices whose neighborhoods change, $t=|S|$, and $E$ be the number of deleted old edges. For $u\in S$ denote the number of lost neighbors by $k_u$ and put $k=\max k_u$. The number of gained neighbors is the same. Only matching edges change, so $k\le d-2-s$. In fact every $k_u\ge2$: the labels reached by the matching edges from $u$ to the other nonanchor branches form one permutation of the sheets other than its own, by the anchor Latin test. A one-entry change cannot leave a permutation.

Fix a lost edge $uv$. Every $w$ in the old $N(v)\setminus S$ was reached from $u$ by the unique route through $v$. The vertex $w$ keeps all its edges; it is nonadjacent to $u$ in both graphs. Therefore a newly gained neighbor of $u$ must supply its new common-neighbor route. For each gained neighbor $z$ there is at most one such $w$, because $v,z$ have at most one common neighbor in the old graph and $w$ was unchanged. Thus $v$ has at least $d-k_u$ neighbors in $S$ in the old graph. In particular the induced old graph on $S$ has minimum degree at least $d-k$.

Three lower bounds now hold simultaneously:
$$
t\ \ge\ \max\{1+2k,\ 1+(d-k)^2,\ 1+k(d-k)\},\qquad
E\ \ge\ t-1+\lceil k/2\rceil.
$$
The first term counts a vertex with $k$ losses and $k$ gains and its distinct changed neighbors. The second uses the girth-five radius-two ball in the minimum-degree-$d-k$ induced graph. The third roots the same tree count at a vertex with $k$ losses, using just its $k$ old lost edges at the first step: each of those neighbors has at least $d-k$ neighbors in $S$, and the second-step vertices cannot collide or return to a first-step vertex. The edge bound adds changed incidences, using at least two at each of the other $t-1$ vertices.

| Extra frozen stars $s$ (besides anchor) | Minimum affected vertices | Minimum deleted matching edges |
|---:|---:|---:|
| 0 | 111 | 138 |
| 1, e.g. the endpoint board is shared | 163 | 189 |
| 2 | 213 | 239 |
| 3 | 261 | 286 |

These are necessary lower bounds, not attained-distance claims. In particular two full exact completions with a fixed order-56 pivot board must differ in at least **378 order-55 cells in total**, absent extra frozen stars. A tiny Latin trade may pass an individual board, but it cannot be the whole change from one exact completion to another. This does not block small edits to incomplete charts: they need not satisfy the unique-route equations on either side of the edit. It also does not assert that any full degree-57 completion exists.

Run `node replay.js` to check the physical forward and reciprocal cell readouts and the bound minimization.
