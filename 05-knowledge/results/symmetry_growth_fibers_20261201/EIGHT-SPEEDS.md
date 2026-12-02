# Eight unit speeds on every septimal clock

**PROVED, with exact finite base cases.** Let $k\ge2$ and let $w_1,\ldots,w_8$ be integers coprime to seven. At every time $t/7^k$ with $7\nmid t$, some $i$ has $\|tw_i/7^k\|<1/14$ **if and only if** seven of the speeds exhaust the seven signed lifts of one class modulo $7^{k-1}$. Equivalently every such eight-speed cover contains a seven-speed cover. At nine speeds the conclusion already fails at denominator 49. No restriction on the magnitudes of the eight speeds is needed.

There is a general prime statement. For an odd prime $p$, the same implication holds for $p+1$ unit speeds at threshold $1/(2p)$ whenever $\sqrt{p^k}\ge72p^2$. In particular **depth $k\ge12$ works simultaneously for all odd primes**. The small-depth qualification matters: six unit speeds at $5^2$ and four at $3^3$ give exceptional covers. A general 13-speed lonely-runner instance can have more active speeds, other valuations and other useful times. LRC(14) remains **OPEN**.

## Counting incidences determines which bounds suffice

Work in the uniform measure on primitive numerators modulo $N=p^k$. A bad mask has measure $1/p$ and takes exactly one last-digit lift of every primitive time modulo $p^{k-1}$. A signed speed parent has $p$ children, whose masks partition the clock. The equality case for $p$ speeds proves that their only covers are full parents. Consequently a cover by $p+1$ speeds with no full parent has distinct signed children. Every last-digit time fiber has exactly one double hit and all other points hit once. There are no triple hits anywhere. Summing the pairwise intersection measures gives **exactly $1/p$**. [Prime-speed equality theorem](LRC.md)

At $N>4p^2$ any masks from two different parents meet. A family supported on at most two incomplete parents therefore misses a point: take a missing child from each parent and intersect their masks. This also deals with a single incomplete parent. [Pairwise disjointness proof, §5](LRC.md)

Write $L,U$ for lower and upper bounds for the overlap of any pair from **different** parents, in units of the full primitive probability measure. Suppose at least three parents occur.

* If one parent has $p-1$ children, the other two speeds are in distinct parents. Call their masks $B,C$ and let $A$ be the missing child of the large parent. A cover requires $A\subseteq B\cup C$. Outside $A$ one child is already present, so the absence of triples forces $B\cap C\subseteq A$. Therefore
  $$
    1/p=\mu(A\cap B)+\mu(A\cap C)-\mu(B\cap C)\le 2U-L .
  $$
* If every parent has at most $p-2$ children and $p\ge5$, at least $3p-4$ pairs come from different parents. The minimum is at multiplicities $(p-2,2,1)$: transferring a child from a smaller to a larger group increases the number of same-parent pairs while respecting the upper bound and keeping three groups. For $p=3$ this case uses four singletons and six cross pairs.

Thus $2U-L<1/p$ and $(3p-4)L>1/p$ (or $6L>1/3$ at $p=3$) suffice. At $p=7$ the second multiplier is 17. Repeated signed speeds reduce to the equality case as soon as one repeated mask is removed. The upper bound matters because the $6+1+1$ configuration comes closest to exhausting the pair budget.

## Finite-clock overlap from a short integer relation

For two unit speeds rescale their phases to $(1,r)$. Let $b$ be the least sup norm of a nonzero point in $y\equiv r x\pmod N$. The circular-gap argument in [the depth reduction](LRC-DEPTH.md) gives $b\le\sqrt N$. Write a shortest point as $p^e(a,c)$, where $a,c$ are coprime, both units modulo $p$ and $p^e\max(|a|,|c|)=b$. Indeed any prime-to-$p$ common divisor could be divided out. Both coordinates are nonzero at the depths under consideration. After scaling the original speed pair by $a$, its phases have coefficients $(a,c+hN/p^e)$ modulo $N$, with $h$ a unit if $e>0$. For a primitive numerator in a fixed class $u\bmod p^e$, the pair traverses the line $(az,cz+hu/p^e)$ on a uniform mesh of spacing $p^e/N$. At $e=0$ the shift is zero and the primitive mesh is obtained by removing the multiples of $p$.

On the continuous line let $K(a,c;\theta)$ be the measure of simultaneous membership of $az,cz+\theta$ in $(-1/(2p),1/(2p))\bmod1$. The [overlap theorem](LRC-OVERLAP.md) gives, for every different-parent pair, the primitive-shift average in the interval
$$
              L_0=1/[p(2p-1)]\ \le\ K_{\rm av}\ \le\ U_0=1/(2p).
$$
For $e=0$ this uses the coprime winding numbers on a single circle. For $e=1$ averaging over primitive shifts gives $(1/p-K(a,c;0))/(p-1)$; the parallel case $|a|=|c|=1$ would be the same signed parent. For $e\ge2$ the average is exactly $1/p^2$. The averaging statements follow by conditioning on one phase and counting equally spaced points; both the full shift grid and its nonprimitive subgrid give the same mass at $e\ge2$.

To control discretization, the two conditions in $z$ intersect in at most
$$
          J=\left\lceil (|a|+|c|)/p\right\rceil
$$
open arcs. In fact their two sets of arc centers have pairwise differences in a translated $1/|ac|$ grid, each once by coprimality. Two arcs meet only if their center difference falls in an open interval of length $(|a|+|c|)/(p|ac|)$, and their intersection is connected since their lengths sum to less than one. For any open interval, the fraction of a uniform $m$-point grid inside differs from its length by at most $1/m$. For $e>0$ the resulting overlap error is at most $Jp^e/N$. For $e=0$, subtract the $(N/p)$-point grid of nonprimitive numerators from the full $N$-point grid and renormalize. The error is at most $2pJ/((p-1)N)$. These estimates allow endpoints on a mesh.

Using the simpler $J\le |a|+|c|\le2b/p^e$ gives error $E\le6/\sqrt N$ in all cases. At $\sqrt N\ge72p^2$, take $L=L_0-1/(12p^2)$ and $U=U_0+1/(12p^2)$. Then $2U-L<1/p$. For $p\ge5$ the gap $L_0-1/[p(3p-4)]=(p-3)/[p(2p-1)(3p-4)]$ exceeds $1/(12p^2)$. At $p=3$, $L_0-1/18=1/90>1/108$. This proves the general all-large-depth result.

## Seven, including its small depths

For $p=7$ and $N\ge7^6$, take $L=1/91-1/500$ and $U=1/14+1/500$. Here are the numerical bounds using the same proof.

* At $e=0$, the error is at most $(2\sqrt N+7)/(3N)<1/500$.
* At $e=1$, it is at most $(2\sqrt N/7+7)/N<1/500$.
* At $e\ge2$ the continuous average is $1/49$ with error at most $2/\sqrt N$. Already at $N=7^6$ this entire interval is inside $[L,U]$.

We have $17L>1/7$ and $2U-L<1/7$. This excludes an exceptional cover at every $k\ge6$. At depths four and five a finite pair calculation proves the same strict inequalities. The table counts just one representative from each pair of opposite primitive numerators, dividing all original sizes by the same factor two. For the tests in count units compare $17\min$ and $2\max-\min$ with the single-mask size.

| $k$ | Single-mask size | Minimum cross-parent overlap | Maximum cross-parent overlap |
|---:|---:|---:|---:|
| 3 | 21 | 1 | 11 |
| 4 | 147 | 12 | 73 |
| 5 | 1,029 | 79 | 515 |
| 6 | 7,203 | 554 | 3,601 |
| 7 | 50,421 | 3,878 | 25,211 |
| 8 | 352,947 | 27,150 | 176,473 |

For depths two and three, the [exact covering replay](lrc_replay.py) exhausts the normalized eight-speed choices after discarding full parents. At depth two there are 42 distinct eight-subset covers, all containing a full parent; among nine-subsets, 175 cover without one. At depth three the search visits 687 nodes and finds no exceptional cover. The strict overlap inequalities alone would fail at depth three. The seven-speed theorem immediately gives the converse at every depth. This completes the all-depth statement.

**FINITE-EXACT.** The [C++ replay](overlap_replay.cpp) uses integer floor sums to count both modular intervals for every signed-unit ratio outside the parent of one at each listed depth, subtracting nonunits. It cross-checks the counts by a separate direct numerator scan through depth five. The [Python covering replay](lrc_replay.py) supplies the base cases and an independent exhaustive check through depth five. Commands and output digests are in the [session receipt](REPLAY.md).

**The smaller primes.** The exceptional depths are exactly $k=3$ at $p=3$ and $k=2$ at $p=5$. For three, depth two has only three signed unit classes, and any cover already contains the sole full parent. The four speeds $1,4,5,7$ supply an exception at 27. For five the six speeds $1,2,3,6,7,8$ supply one at 25. The finite pair replay with arguments 3 and 5 verifies the two strict inequalities above for all $4\le k\le12$ at prime three and $3\le k\le10$ at prime five; pairwise disjointness recovers the parents throughout those ranges. Beyond them the general analytic bound applies. Thus universality in the depth variable has different starting points even at neighboring primes.
