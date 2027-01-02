# Sparse deletion sites: path multiplicity times entropy

Take $n\ge8$ integer gaps $g_0,\ldots,g_{n-1}$ in the [folded-minor problem](https://github.com/eliottcassidy2000/math/commit/52d96ef86d7a2c0f6c0e51dfc32d7594ae88eae7). Keep positive cells and every fully present square determinant at least half its diagonal product. Mark any subset of the boundaries $j$ authorizing a merge of $g_{j-1},g_j$. Require the condition before and after each single allowed merge, optionally also after any simultaneous disjoint collection of such pairs. No longer block need be tested. The marks may be arbitrarily sparse, even absent.

On indices $0,\ldots,N=n-2$ draw every jump $j\to j-1$ and additionally $j\to j-2$ for marked $j\ge2$. Let $Q_i$ count paths **from any start** ending at $i$, including the empty path there:
$$Q_i=1+Q_{i+1}+\mathbf1_{i+2\ \mathrm{marked}}Q_{i+2},$$
with terms outside the range zero. Put $K=\sum Q_i$ and $\pi_i=Q_i/K$. With absolute constants and natural logs, the minimum span satisfies
$$\boxed{\log W\asymp K(1+H(\pi)),\qquad H(\pi)=\sum_i\pi_i\log(1/\pi_i).}$$

Thus no marks gives order $n^2\log n$, all marks gives order $\varphi^n$, and one mark every $p\ge2$ positions for fixed $p$ gives order $2^{n/p}$ (constants may depend on $p$). Indeed an unmarked single-step update copies the previous homogeneous value, so each isolated two-step option doubles it. Consequently $Q_i\asymp_p 2^{(N-i)/p}$ by summing over starts (at most a bounded endpoint ambiguity), and entropy is bounded. For a general periodic marking the exponential rate of log-span is the per-step Perron root of the period product of the matrices with rows $(1,\mathbf1_{j\text{ marked}}),(1,0)$; for a pattern with a zero the product has rank one and the all-one case is Fibonacci. For nonperiodic patterns the inhomogeneous recursion above retains the spacing effect.

## Sufficiency

Use the [merged-tag proof](https://github.com/eliottcassidy2000/math/commit/3fd20c920c3d79be20096551ee8312fad184ec94), replacing the forcing $j+1$ by
$$f_j=16+\lceil2\log_2(K/Q_j)\rceil,\qquad r_j=f_j+\sum_{j\to t}r_t,\qquad g_{j+1}/g_j=2^{r_j},\quad g_0=1.$$
Now $\sum r_j=\sum Q_i f_i$ by path expansion. Each surviving gap is dominated by its last original index. The adjacent dominant log-ratios are consecutive blocks of $r$ of lengths one or two. If the first block ends just before index $j$, its length-two case requires precisely mark $j$. The next block therefore exceeds the first in log by at least $f_j$. These $j$ are distinct. Since $r_j\ge16(j+1)$, the folded entries differ relatively by less than $1/8$ from their last tags by the same binomial estimate. In any selected square, its successive diagonal cross ratios are products over rectangles. Their top-left corners have distinct antidiagonals, so the sum of their square roots is at most $(9/7)\sum2^{-f_j/2}\le(9/7)/256$. The diagonal balancing and row-product estimate of the linked proof then give the required half margin. This works simultaneously for all disjoint merges.

## Necessity: retain the cost even before the first permitted merge

Write $D_{i,j}$ for the undeleted folded array and $x_{i,j}=D_{i,j+1}/D_{i,j}$. Use
$$b_j=\log x_{2,j-2},\qquad 3\le j\le N.$$
This choice avoids assuming the original gaps are initially rising. The [consecutive proof](https://github.com/eliottcassidy2000/math/commit/52d96ef86d7a2c0f6c0e51dfc32d7594ae88eae7) gives $x_{2,c}\ge2$ for $c\ge1$. Thus $x_{2,c+1}-1\ge2(x_{2,c}-1)$, giving $b_j-b_{j-1}\ge\log(3/2)$. Also
$$\sum_{j=3}^N b_j=\log(D_{2,n-3}/D_{2,1})\le\log W,\qquad
\sum_{j=4}^N e^{-(b_j-b_{j-1})}=O(1).$$
For the latter, the elementary ratios $x_{2,c}/x_{3,c}$ equal $(x_{2,c}-1)/(x_{2,c+1}-1)$, within factor two of $x_{2,c}/x_{2,c+1}$. Along an antidiagonal each elementary ratio changes by a bounded factor in total, since the log errors from row $i$ are $O(2^{-i})$. The two largest squares starting at $(2,1),(3,1)$ sample every such antidiagonal, and each diagonal sum is at most $\log2$ by the contiguous determinant inequality there.

Ignore marked jumps with $j<5$. If the first remaining mark is $s$, also omit all marked jumps with $j<s+20$. Only a bounded number are lost. Write $q_j=g_{j+1}/g_j$. As in the merged-tag proof, not all of $q_{s-2},q_{s-1},q_s$ can lie between .9 and 1.1, or merging at $s$ contradicts the two-row test. Hence $q_j>1000$ from $s+14$ on, where defined. There $D_{2,i}=g_{i+2}-2g_{i+1}+g_i$ for $i\ge s+14$, so $|b_j-\log q_j|<.01$ for $j\ge s+16$. At each retained mark the test after merging forces
$$q_j\ge 2q_{j-2}(1+q_{j-1})-1.$$
Consequently $b_j-b_{j-1}-b_{j-2}\ge .3$ at every retained mark.

Use the shortened graph on $3,\ldots,N$ with all ordinary steps and just the retained jumps. Denote its weights and total by $Q'_i,K'$. Write $c_j=b_j-\sum_{j\to t}b_t$ in this graph, so $c_j\ge .3$ everywhere, and $\sum b_j=\sum Q'_j c_j$. On unmarked updates $\sum e^{-c_j}=O(1)$ by the diagonal estimate. Thus
$$\sum_{\rm ordinary} Q'_j\log(K'/Q'_j)\le\sum_{\rm ordinary} Q'_j c_j+O(K')$$
by $\log t\le t$ applied to $K'e^{-c_j}/Q'_j$. At retained marks $Q'_{j-2}\ge2Q'_j$, so the weights at every other marked index decay at least geometrically, using monotonicity. Their combined entropy cost is $O(K')$, for example by $t\log(1/t)\ll\sqrt t$. This proves necessity in the shortened graph.

Restoring a missing length-two edge at most doubles every path count: replace each use by its two unit steps, injectively among paths using it. Restoring the three initial indices adds only a bounded multiple of the weight at 3 plus a bounded constant, by the backward recursion. Thus $K\asymp K'$ and each old weight changes by bounded factors. The three extra entropy terms are $O(K)$. This gives the result for the full graph. No conclusion on the occurrence of these patterns among consecutive primes is assumed.
