# How many centers must fail together?

**PROVED.** Let $L$ be a 53-branch exterior of reciprocal matching tables with girth at least five and $M$ its missing graph. Assume all $M$-edges have at most 57 common neighbors. Let $B$ be the set of centers of induced five-tip stars in $M$ with at least three tips in one branch. Then either the exterior extends or the following bounds hold.

| Extra assumptions | Lower bound on $|B|$ |
|---|---:|
| None | 105 |
| $51\le\lambda$ and $\mu\le12$ | 1,908 |
| The preceding row and every point off any 53-clique has at most four contacts on it | 2,627 |

Here $\lambda$ counts common neighbors on edges, $\mu$ on nonedges. All the extra assumptions are necessary in a completion. The bounds count **distinct centers**. With no extra assumptions, $B$ meets at least 47 branches by [the seven-branch criterion](../moore57_lines_20261228/STARS.md). In fact if any branch misses $B$ then $|B|\ge260$ in the nonextending case. The bounds are necessary, with no claim of sharpness.

## Overlapping lines cost at least 260 centers

Call every 53-clique a line. At each point $x$ look at the lines through it. Their 52-element parts away from $x$ are either disjoint or intersect in at least 46 points, since an edge on two lines has at most 57 common neighbors. Thus intersection of the parts is transitive, since $2\cdot46>52$. The union of a group of intersecting parts has size at most 58. Indeed fix one part. Each of its members has at most six further neighbors inside $M(x)$, and each added point sees at least 46 of its members. This adds at most $\lfloor52\cdot6/46\rfloor=6$ points.

Suppose two distinct lines intersect in $s\ge2$ points. Then $47\le s\le52$. At each point of that intersection there are at most three groups of parts, since four would require at least $4\cdot52+1$ neighbors. Thus at least $208-3\cdot58=34$ incident edges lie on **no** line. Both ends of every such edge belong to $B$, by the [local star lemma](../moore57_lines_20261228/STARS.md#A-local-lemma-with-no-nonedge-bound).

Select 34 such endpoints for each of the $s$ centers. They all lie outside the two lines. For any two centers the two lists share at most $57-(104-s)=s-47$ points since the union of the lines already supplies $104-s$ common neighbors. By Cauchy on the occurrence counts, the total number of distinct centers, including those on the intersection, is at least
$$
     s+\left\lceil\frac{s\cdot34^2}{34+(s-1)(s-47)}\right\rceil\ \ge\ 260 .
$$

## When no pair of lines shares an edge

All lines together now give an edge packing. A point off $B$ lies on four lines by the local lemma. Conversely four lines at a point partition its neighbors into four cliques, excluding even an unrestricted five-tip star. Thus the points with $\delta_v=4-\#\{\text{lines at }v\}>0$ are exactly $B$. Let $e$ be 224 minus the number of lines. Every branch has total deficit $e$, since each line meets it once. With $e=0$ the [uncolored theorem](../moore57_lines_20261228/COLOR.md) gives completion. Otherwise every branch meets $B$.

A vertex with $\delta_v\ge2$ has at least 104 neighbors on uncovered edges, all in $B$, giving 105. If every positive deficit equals one, $|B|=53e$. For $e=1$ the uncovered edges would be a regular graph of degree 52 on 53 points, a further line. Thus $e\ge2$ and $|B|\ge106$ in that case.

## Integer improvement of the spectral bound

With both common-neighbor bounds, the [packing theorem](../moore57_lines_20261228/PARTIAL.md) excludes overlapping lines and gives $e\ge72$ and minimum positive deficit $r=2$ or greater in a noncompletion. With the further four-contact assumption [two-line propagation](../moore57_lines_20261228/TWO.md) gives $e\ge148$ and minimum positive deficit at least $r=3$. For $b=|B|$ the spectral inequality of the packing theorem and the **individual** branch counts give
$$
    \left\lceil\frac{2968\cdot848e}{848e+225(224-e)}\right\rceil
           \ \le b\le\ 53\lfloor e/r\rfloor .
$$
The left inequality is automatic if $b=2968$. Otherwise use the two quadratic bounds there with the positive factor $1-b/2968$ canceled. This already excludes $e=73$ in the first case and $148,149$ in the second. Thus **75 lines** suffice under the four-contact assumption, improving 77.

Let $F(n,s)$ be the minimum sum of squares of $n$ nonnegative integers of sum $s$, attained by the two adjacent integers around $s/n$. Let $f=\mathbf1_B$, $d=Lf$ and $g=N^t f$ for the incidence $N$ of all known lines. The uncovered part of $4I+M$ including its diagonal deficit is supported on $B$ with row sums $53\delta_v$. Thus
$$
 \begin{aligned}
 f^t(4I+M)f&=53^2e+\|g\|^2,\quad \sum g=4b-53e,\\
 &=56b+b^2-\sum_{\text{branches }C}|C\cap B|^2-\sum_v d_v^2-\sum_{v\in B}d_v .
 \end{aligned}
$$
The second evaluation uses the exterior short-route identity. Therefore
$$
 53^2e+F(224-e,4b-53e)
 \le 56b+b^2-F(53,b)-
 \min_{0\le a\le52b}\{F(b,a)+a+F(2968-b,52b-a)\}.
$$
Only the possible small endpoint values need testing. For $e=72$, the margins for $b=1903,\ldots,1908$ are $-163,-84,-64,-42,-18,8$. For $e=150$ the margins at $2625,2626,2627$ are $-102,-24,28$. Larger admissible $e$ give at least 1,930 or 2,631 respectively by the increasing spectral bound. These are [integer calculations](check_centers.out). Run `python3 -B check_centers.py | diff -u check_centers.out -`.

## The remaining endpoint has an exact defect of eight

With the two common-neighbor bounds, fewer than 1,930 centers in a noncompletion would now require exactly $e=72$, $b=1908$. Every branch has exactly 36 centers and each lies on precisely two lines. Substitution in the two evaluations gives
$$
 \sum_{v\in B}(d_v-33)(d_v-34)+
 \sum_{v\notin B}(d_v-34)^2+
 \sum_j(g_j-25)(g_j-26)=8 .
$$
Thus, for instance, at most four of the 152 line counts can be outside $\{25,26\}$. There is also a pointwise equation. Set $h=(I+L)f-34\mathbf1$ and $q=g-25\mathbf1$. Every branch sum of $h$ is four, $\sum_jq_j=16$, and
$$
                       Lh+Nq=4\mathbf1 .
$$
Indeed the uncovered contribution at a center is 106, while $N\mathbf1=4\mathbf1-2f$. Hence $(4I+M)f=100\mathbf1+56f+Nq$. The short-route expression gives $104\mathbf1+56f-Lh$. These signed equations are exact over the integers and therefore also modulo 71. They do not by themselves exclude the endpoint.
