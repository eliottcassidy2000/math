# Every surviving receiver needs three vertices to meet its directed cycles

**PROVED with finite-exact quotient inputs.** In the 458 two-contact unit pairs, choose any of the ten unused sites and replace it on both sides by the same arbitrary tournament. If the resulting pair has heights $E_{61}-1,E_{61}+1$, the inserted tournament stays intransitive after deletion of any two vertices. This includes every contact word on a transitive spine and arbitrary contacts from two distinguished vertices to the spine and each other. The previous unrestricted screen left 51 combinations of exterior, receiver size and endpoint order. The argument below excludes a feedback vertex set of size at most two in every one. [Unit-pair universe and reduction to 51](RECEIVERS.md)

For each exterior let $F(d)$ be the **pair** of its heights with a transitive receiver of order $d$. In each coordinate it equals $\sum_r c_r r!{d\brace r}$ with the appropriate exterior quotient-word counts $c_r$. For a receiver on $n$ vertices, a packing of disjoint odd directed cycles contributes $2^h F(n-j)$ when it has $h$ nontrivial cycles and $j=\sum_C(|C|-1)$. The empty packing contributes $F(n)$. All deficits $j$ are even. Define the required increment $Y=(E_{61}-s,E_{61}+s)-F(n)$, with the sign fixed by the earlier screen.

## One distinguished vertex

Put $m=n-1$, and order the spine transitively. Record a 1 when the distinguished vertex beats a site. A cycle of length $j+1$ corresponds to a $j$-subset of the spine whose first bit is 1 and last bit is 0. In particular its count is at most

$$
 B(m,j)=\binom mj-\binom{\lfloor m/2\rfloor}j-\binom{\lceil m/2\rceil}j .
$$

Every eligible subset uses both colors. With fixed color counts $a,b$, the number of mixed subsets is $\binom mj-\binom aj-\binom bj$. Discrete convexity maximizes this when $a,b$ differ by at most one. Putting all the ones first realizes every mixed subset and simultaneously attains all the bounds. At any nonnegative integer $q$ the slot-cover polynomial therefore has the sharp upper bound $q^n+2\sum_{j\ge2,\ j\ {\rm even}} B(m,j)q^{n-j}$.

All nontrivial cycles share the distinguished vertex. Consequently the required increment belongs to the Minkowski sum of the segments $[0,2B(m,j)] F(n-j)$. Of the 51 candidates, 36 exceed a coordinate upper bound and the other 15 violate a determinant bound for this convex polygon.

## Two distinguished vertices

Now $m=n-2$. Each directed cycle must use a distinguished vertex. Write $x_j^{(1)},x_j^{(2)},x_j^{(3)}$ for the total packing weights of deficit $j$ of the following three kinds.

| Kind | Packing | Upper bound on its weight |
|---|---|---|
| 1 | One distinguished vertex in one cycle | $4B(m,j)$ |
| 2 | Both in one cycle | $2\binom m{j-1}(2^{j-1}-1)$ |
| 3 | Both in separate cycles | $4\sum_{k=2,4,\ldots,j-2} B(m,k)B(m-k,j-k)$ |

For kind 2, allocate each of the chosen $j-1$ spine vertices to one of the two gaps between distinguished vertices. Its order in that gap is forced. Of the two allocations that leave one gap empty, at least one requires the distinguished arc in the wrong direction. For kind 3, choose the spine vertices forming the cycle through the first distinguished vertex, then apply the one-vertex bound to the remaining spine. The two cycles have weight four together.

The same polygon test with summed upper bounds now eliminates 28 candidates by a coordinate upper bound and 21 by a determinant. To reproduce the determinant test take the determinant against each segment direction $v$. The projection of $\sum[0,b_j]u_j$ has minimum $\sum\min(0,b_j\det(v,u_j))$ and maximum $\sum\max(0,b_j\det(v,u_j))$. Any violated interval certifies exclusion.

## Why the remaining large cycles cannot be chosen independently

Both cases left have exterior $(113,956,2,7)$, ordered sign $+1$, and sizes 43 and 45. Within each kind count pairs of packings connected by deleting two interior spine sites from the same cycle. Every occupied gap keeps its first and last spine site. All remaining arcs within that gap persist by transitivity. This gives linear constraints

$$
 D_j x_j \le I_j x_{j-2}
$$

within each kind. Here $D_j$ is a lower bound on possible deletions from the longer packing and $I_j$ an upper bound on insertions into a shorter one. Set a binomial with invalid arguments to zero.

| Kind | $D_j$ | $I_j$ |
|---|---|---|
| 1 | $\binom{j-2}2$ | $\binom{m-j+2}2$ |
| 2 | $\binom{j-5}2$ | $4\binom{m-j+3}2$ |
| 3 | $\min_{k=2,4,\ldots,j-2}\{\binom{k-2}2+\binom{j-k-2}2\}$ | $2\binom{m-j+2}2$ |

In kind 1 one gap protects at most two ends. In kind 2 there are $j-1$ spine sites, at most four protected ends, and four assignments of two new sites to the gaps. In kind 3 the two cycles use $k,j-k$ spine sites. Both inserted sites must go into one of the two cycles. The packing weight stays constant under each deletion. An empty minimum imposes no restriction.

For both sizes choose the normal $v=F(1)=(67845,67843)$. Within each kind, partition the successive even deficits into intervals on which $D_j I_j>0$ links consecutive terms. On each interval start with $L=1$ and multiply successive $L_j$ by $I_j/D_j$. The sequence $x_j/L_j$ is nonnegative and decreasing. All prefix sums of $L_j\det(v,F(n-j))$ on these intervals are nonpositive, as checked with exact rational arithmetic in the replay. Summation by parts then gives $\sum_j x_j\det(v,F(n-j))\le0$ within each kind. The targets have the opposite signs.

| Receiver size | $\det(v,Y)$ |
|---:|---:|
| 43 | 8,942,411,851,719,512,775,901,242,736,762,597,728 |
| 45 | 96,119,432,651,382,047,971,550,533,463,071,500,720 |

This last exclusion uses only the order in which smaller cycles are forced by the longer ones. The exact crossing for general receivers remains open.

**General deletion inequality.** For a feedback vertex set of size $f$, fix the $t$ distinguished vertices occupied by a packing, their cyclic order in each of its $b$ cycles, and the resulting group sizes $t_1,\ldots,t_b$. Let $m=n-f$ and let $u=j-t+b$ be the total number of occupied spine sites. The same inequality $D_jx_j\le I_jx_{j-2}$ holds with

$$
 D_j=\min_{\sum_i u_i=u}\sum_i\binom{\max(0,u_i-2t_i)}2,\qquad
 I_j=\binom{m-u+2}2\sum_i t_i^2 ,
$$

where $u_i$ are nonnegative and $u_i+t_i$ must be odd and at least three. At most $2t_i$ spine sites serve as ends of a gap on cycle $i$. On insertion, the two new spine sites must enter the same cycle, with $t_i$ gap choices for each. If a cycle originally uses only distinguished vertices, it has no deletion within the spine. The displayed bounds incorporate that case. The numerical exclusion here uses $f\le2$.

With the two transcripts produced in [the preceding search](RECEIVERS.md), run the following from this directory. The replay uses standard-library integers and rational arithmetic.

~~~sh
python3 -B receiver_cycles.py < /tmp/chan-unit-profiles > /tmp/receiver-cycles.out
python3 -B apex_receivers.py /tmp/chan-unit-profiles /tmp/receiver-cycles.out
~~~
