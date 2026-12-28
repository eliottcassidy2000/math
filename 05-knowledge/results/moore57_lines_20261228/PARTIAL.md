# Completing a packing of 153 lines

**PROVED.** Use the 53-by-56 exterior and missing graph $M$ from [uncolored recovery](COLOR.md). Write $\lambda(x,y)$ for the number of common $M$-neighbors of an adjacent pair and $\mu(x,y)$ for that number for a distinct nonadjacent pair, including pairs in one branch.

> The exterior extends to a degree-57 Moore graph if and only if $51\le\lambda(x,y)\le57$ and $\mu(x,y)\le12$ on the indicated pairs and $M$ contains **153 distinct cliques of size 53**.

Every packing of that size extends. Among graphs satisfying the count bounds, the number of such cliques is either at most 152 or exactly 224. No prospective intersections, class labels or ordering are prescribed.

In a completed geometry every edge lies on a line with 51 other points. Further common neighbors correspond to an ordered pair of distinct classes among the other three. For a nonedge the two classes can be any distinct pair of the four. This proves the bounds are necessary, using [forced coloring](COLOR.md). We prove sufficiency by peeling partially covered points, then excluding a small nonempty remainder by a spectral estimate.

## 1. Six contacts suffice for local propagation

Call any 53-clique a line. It meets each branch once. A vertex $x$ outside a line $K$ has at most six neighbors on $K$.

To see this, let $S$ be its neighbors there and put $s=|S|$. The member of $K$ in the branch of $x$ is nonadjacent to $x$, so $s\le12$ by $\mu$. For the $208-s$ neighbors $w$ of $x$ outside $K$ write $a_w$ for their numbers of neighbors in $S$. Each point of $S$ has at least $51-(s-1)$ common neighbors with $x$ outside $K$. Each pair in $S$ has at most six common neighbors outside $K$, one already being $x$. Therefore
$$
             \sum a_w\ge s(52-s),\qquad
             \sum\binom{a_w}{2}\le5\binom{s}{2}.
$$
Given the first bound, the smallest possible sum of binomial coefficients occurs by balancing entries differing by at most one, since transferring a unit between entries differing by at least two strictly reduces the sum. The following bounds exclude every $s\ge7$.

| $s$ | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|---:|
| Lower bound by balancing | 114 | 152 | 188 | 246 | 311 | 372 |
| Upper bound by pairs | 105 | 140 | 180 | 225 | 275 | 330 |

Two distinct lines cannot share an edge. Such lines would intersect in at least $104-57=47$ points by the common-neighbor bound on that edge, violating the six-contact bound for any point in their difference.

Keep any collection of known lines. At a vertex $y$ on exactly three of them, write $Y$ for the 52 neighbors outside these three lines. Each $x\in Y$ has at least $51-3\cdot5=36$ neighbors in $Y$, since its at most six contacts with each known line already include $y$. Nonadjacent $x,z\in Y$ would have at least $36+36-50=22$ common neighbors in $Y$, exceeding 12. Hence $Y\cup\{y\}$ is another line. Add it and repeat.

## 2. A stopped remainder costs at least 72 lines

At a stop let $e$ be 224 minus the number of known lines. For a vertex $v$ let $\delta_v$ be four minus the number of known lines through it. Each branch has $\sum\delta_v=e$ because each line uses one point per branch. If $e>0$, the active set $T$ of vertices with positive $\delta_v$ has every $\delta_v\ge2$ there. Put
$$
          n=2968,\qquad x=e/224,\qquad p=|T|/n\le2x.
$$
Let $N$ be the incidence matrix of the known lines only, and $R$ the adjacency of the edges remaining after their removal. Then
$$
          W=4I+M=NN^t+R+\operatorname{diag}(\delta).
$$
The last two terms are supported on $T\times T$ with row sums $53\delta_v$. The total active incidence of known lines is $4n(p-x)$. For $f=1_T$ the sum-of-squares inequality over the $224(1-x)$ known columns gives
$$
              \frac{f^t W f}{n}\ \ge\
                 212x+\frac{212(p-x)^2}{1-x}.                  \tag{1}
$$
Keeping this incidence term improves substantially on counting just the edges of the remainder.

On the other hand the exterior route identity holds before any full decomposition:
$$
      W=56I+J-I_{53}\otimes J_{56}-L^2-L,
$$
where $L$ is the given matching adjacency. The constant eigenvalue is 212. On its orthogonal complement $W\le(225/4)I$ by completing the square in $L$. Consequently
$$
               \frac{f^t W f}{n}\ \le\
                 212p^2+\frac{225}4 p(1-p).                   \tag{2}
$$
Subtract $212p^2$ and cancel $1-p>0$ for $0<e\le71$. This gives
$$
              212x(1-p)\le \frac{225}4p(1-x).
$$
Using $p\le2x$ forces $x\ge199/623$, or $e\ge72$, a contradiction. Hence starting with 153 or more lines leaves no remainder. The 224 lines then partition the edges, so [uncolored recovery](COLOR.md) completes the graph. The argument gives no example of a stopped packing at 152 lines.
