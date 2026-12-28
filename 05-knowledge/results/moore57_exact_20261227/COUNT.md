# At most 272 extra matching tables to specify an exact score

**PROVED with FINITE-EXACT bounds.** Fix an arbitrary legal four-branch chart, with all 218 incident tables labelled and fixed. For **every** completion there is a subset of at most **272 of the 1,378 exterior tables** whose values force that completion by polynomial-time propagation. The subset may depend on the solution. A uniformly random order as specified below needs at most 274.362775 tables in expectation, for each fixed completion.

There are fewer than $2^{14122}$ labelled exact scores in a chart. More constructively, the random procedure below returns each particular solution with probability at least $2^{-14121.083907}$. These bounds do not imply the existence of a single solution. They make no symmetry assumption on the permutations.

## 1. Counting the overlaps already present in the four stars

Fix a putative solution. At an intermediate stage there are $p\ge4$ complete stars and $n=56-p$ potential targets for the next source branch. Fix a leaf $x$ in a branch $i$ outside the $p$. A missing edge $xy$ to another unrevealed branch is a false option. Keep it only if no known path of length two or three forbids it. The midpoint must be hidden, leaving at most $n(n-1)$ options before three-edge paths are counted.

For each ordered pair $a,b$ of different revealed branches, use the edge from $x$ to $x_a$ in $a$, then to $z_{ab}$ in $b$. There are $n$ neighbors $y$ of $z_{ab}$ on the target branches. Each is a nonneighbor of $x$ by girth. Its midpoint with $x$ cannot be in $a$ by triangle exclusion or in $b$ by the matching rule. For any other revealed $c$, at most one $y$ has midpoint $x_c$, since $z_{ab}$ and $x_c$ have at most one common neighbor. Thus this arc eliminates at least $n-p+2$ of the options with hidden midpoint.

Two arcs hitting the same $y$ have different origins and different destinations by the [neighbor matching](STARS.md). They have at most one such $y$ by square exclusion at their two different $z$ vertices. Write
$$
 m=p(p-1),\qquad D_1=m\max(0,n-p+2),\qquad D_2=m(m-2p+3)/2.
$$
The sum of hit counts is at least $D_1$, and the sum of unordered pairs of hits is at most $D_2$. For any positive integer $s$ and hit count $v$,
$$
 {\bf1}_{v>0}\ \ge\
 \frac{2(sv-\binom v2)}{s(s+1)} .
$$
This follows from $(v-s)(v-s-1)\ge0$. In particular a uniform bound per source leaf, averaged over the $n$ target branches, is
$$
 f^{\rm loc}_p=n-1-\frac1n
          \max_{1\le s\le p}\frac{2(sD_1-D_2)}{s(s+1)}.
$$
For four branches the twelve directed arcs account for at least $600-42=558$ eliminations, leaving just **2,094** possible $y$ per $x$ in the starting count of [the 15-star argument](STARS.md).

## 2. Averaging over the revealed branches

Take a uniformly random order of the 53 exterior branches. Reveal the tables of one source branch at a time, in a fresh uniformly random order among the targets still missing. For $p=4,\ldots,27$ the $p-4$ new complete stars form a uniform subset. In the notation of [the independent-set bound](STARS.md), use
$$
 V(t,j)=B(42+j,p-4,t,4-j),\qquad
 V(t,j)\le c+at+bj .
$$
Choose $c=V(0,0)$, the smallest slope $b$ covering the cases $t=0$, and then the smallest $a$ covering all cases with $t>0$. Both slopes are nonnegative, checked for every $p$.

The directed gap and two-cycle counts per initial $x$ stay at most 832 and 1,326 respectively. The improved base count applies to the constant term. There are $53\cdot56$ possible initial leaves and each unordered false option has two ends. Thus the expected number of unordered false options before processing the next star is at most
$$
 E_p=1484\frac{2094c+1326a+832b}{\binom{53}{p-4}}.
$$
In particular $E_{15}=648539039552/51363715<12627$. The chance of successful [15-star recovery](STARS.md) is therefore at least $1-E_{15}/18780>0.3276$ and some 11 additional stars have $F_0\le12626$.

Conditional on the complete stars the next source and a single target are a uniform ordered pair among the remaining $n+1$ branches. Averaging also over source slots, a bound on the mean false options per slot into that target is
$$
              f_p=\min\left(f_p^{\rm loc},
                           \frac{E_p}{56\binom{n+1}2}\right).
$$

## 3. A surviving option needs all its witnesses to remain hidden

Within this star, consider the moment when $k$ target tables remain including the next table. Each candidate $xy$ still present at the **start** of the star, if false, uses $p$ different witnesses. For each revealed branch $a$, let $y_a$ be the neighbor of $y$ there. The matching of neighbors gives a path
$$
                       x,\ x_{b(a)},\ y_a,\ y .
$$
The $p$ labels $b(a)$ are distinct, different from the target branch and outside the $p$ full stars, or the candidate would have been deleted. As soon as the table to $b(a)$ is known, this entire path is known. This is a constraint on arbitrary nonlinear permutations.

Given the next target, the other $k-1$ remaining targets are a uniform subset of the other $n-1$. Hence the mean number of remaining false options per slot is at most
$$
                  z_{p,k}= f_p\,\frac{\binom{k-1}p}{\binom{n-1}p}.
$$
For $p\ge28$ one already has $n-1<p$, so all false options are excluded before starting that star. This recovers the [28-star result](../moore_branch_star_uniqueness_20261129/README.md) here by direct propagation.

For each table delete short-path conflicts. Repeatedly fill rows or columns with a single option. Request the table only if this leaves a choice. With at most one false option in the table all rows except possibly one have unique answers, and the final slot is then forced. Thus the expected number of requests for the star is bounded by
$$
 H_p(f_p),\qquad
 H_p(f)=\sum_{k=1}^{n}
 \min\left(1,28 f\frac{\binom{k-1}p}{\binom{n-1}p}\right),
$$
using both the bound 1 and half the expected total number of false entries.

For **each** fixed source and preceding set of complete stars, averaging just the order within the current star gives an order needing at most $\lfloor H_p(f^{\rm loc}_p)\rfloor$ requests. The best order does at least as well as the random order, and later full stars see the same data whichever order was used here. The [integer summation](check_count.out) gives
$$
 \sum_p H_p(f_p)\le274.362775,\qquad
 \sum_p \min\left(H_p(f_p),\lfloor H_p(f^{\rm loc}_p)\rfloor\right)
 \le272.954856.
$$
Some order therefore needs at most 272 tables. Supply those tables up front. Every singleton inference used in the successful order remains valid with these extra true edges, so no order needs to be supplied to [the decoder](decode.py). It is enough to give the indices and permutations. This is a bound on certificates, not a strategy guaranteed to locate the best order without knowing the solution.

## 4. A sampling bound for every exact score

Use the same random orders of branches and of target tables. At the start of each table remove the edges forbidden by known paths of length two or three. Take a uniformly random order of its 56 rows. For each row choose uniformly from its still unused permissible targets. Abort on an empty choice. At the end check the full graph, for example with [the two-root equations](ROOTS.md).

To bound the probability of one particular completion, follow its correct choices and fix all the orders. The probability of this path is $2^{-C}$, where $C$ sums the base-two logarithms of the numbers of choices. Consider a row that starts its table with $j$ options. Each option is the correct target of a different row. In the random row order the position of our row among those $j$ rows is uniform. Thus the number of options left at its turn is uniform on $1,\ldots,j$. Its expected cost is $\log_2(j!)/j$. This is the random-order argument behind the permanent bound, included here so no independence of successive tables is needed.

Use a piecewise linear increasing concave upper bound $L$ on these integer costs. The [checker](check_count.py) uses upper rational approximations to $\log_2(j!)$ from 32 rounds of squaring the normalized mantissa with upward rounding, then divides by $j$. It checks decreasing positive differences for the resulting 56 values. Averaging over rows and orders, concavity gives
$$
 \mathbb E C\le 56\sum_{p=4}^{27}\sum_{k=1}^{56-p}
                         L(1+z_{p,k})\le14121.083907 .
$$
All positions after $p=27$ are forced. Convexity gives $\mathbb E\,2^{-C}\ge2^{-\mathbb E C}$. Different labelled completions are disjoint outcomes of the same procedure. Consequently their number is at most $2^{14121.083907}$. The bound is per fixed chart. Computationally, a success probability guaranteed only at this scale leaves a prohibitive search.

**Reproduction.** Run `python3 -B check_count.py | diff -u check_count.out -`. It uses the independent-set recurrence from `check_stars.py` and rational arithmetic throughout. The display rounds bounds upward to six decimal places. No enumeration of charts or global solutions is used.
