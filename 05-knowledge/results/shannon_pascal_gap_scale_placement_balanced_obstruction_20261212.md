# Arranging Pascal gap scales: the first incompatibility is at six rows

This is the finite arrangement problem arising from [Euler's gap-scale formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797047415611609) and [Euclid's mixed-scale extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797047334881069), within one pooled block. Fix the multiset of gap exponents and allow them to be assigned to positions. These assignments are possible in the tilted-bias model: independently prescribe positive prefix excesses with these scales, put zero excess at both ends, and recover the log-odds deviations by adjacent differences. Concerns about different exponential likelihood costs are separate. We optimize the polynomial power after each arrangement's *own* likelihood cost has been factored out.

For a row order and placed gap exponents $a_1,\ldots,a_{b-1}$, write
$$
M=\sum_{i<j}\max_{i\le \ell<j} a_\ell .
$$
The other terms in the polynomial exponent are independent of the order, so maximizing $M$ minimizes that penalty. Write $\beta_1\ge\cdots\ge\beta_{b-1}$ for the exponent multiset in decreasing order, and $\delta_k=\beta_k-\beta_{k+1}$. Cut at the $k$ largest gaps; the resulting $k+1$ contiguous blocks have sizes $s_{k,j}$. Then exactly
$$
M=\binom b2\beta_{b-1}+\sum_{k=1}^{b-2}\delta_k
\left[\binom b2-\sum_j\binom{s_{k,j}}2\right].
$$
Indeed a row pair receives the increment $\delta_k$ precisely when some one of those $k$ cuts separates it. Zero increments make tied-scale choices irrelevant.

**Sharp lower bound.** The greatest possible $\sum_j\binom{s_{k,j}}2$ is $\binom{b-k}2$, since merging mass into the largest block until the others are singletons never decreases it. All these maxima are attained simultaneously by cutting off an endpoint at each step. Hence $M_{\min}=\sum_{i=1}^{b-1}(b-i)\beta_i$.

**Balanced upper bound and its first failure.** Let $T_k$ be the smallest possible within-block sum at threshold $k$, obtained by giving the $k+1$ blocks sizes differing by at most one (move one unit from a larger block to a smaller when the gap is two or more). Substituting $T_k$ gives a universal upper bound $U$. For $b\le5$, balanced profiles are compatible at every threshold. The only nontrivial paths are $4\to 2+2\to2+1+1$ and $5\to3+2\to2+2+1\to2+1+1+1$.

At $b=6$ the first two balanced partitions are $3+3$ and $2+2+2$. The second cannot refine the first. The loss from at least one of their individual optimums is at least one integer pair, so the weighted loss is at least $\min(\delta_1,\delta_2)$. Both one-pair choices are attainable:
- $6\to3+3\to3+2+1\to2+2+1+1$ loses one pair only at threshold two.
- $6\to4+2\to2+2+2\to2+2+1+1$ loses one pair only at threshold one.
After the displayed profiles, split remaining doubletons. Thus at six rows the exact maximum is $U-\min(\delta_1,\delta_2)$. There is no need for fine-scale asymptotics to see this first nonlocal cost.

**Finite exact optimization at arbitrary fixed b.** Keep as state the unordered integer partition of $b$ into current block sizes. A transition replaces one part $t$ by $u,t-u$ with $1\le u<t$. Its reward at threshold $k$ is $\delta_k[\binom b2-\sum_j\binom{s_{k,j}}2]$. Maximizing accumulated reward on this layered graph returns the exact optimum: every cut placement produces such a history, and conversely each split history can be realized contiguously by splitting a physical block of that size. The state count is at most the number of integer partitions of $b$; permutations of the scale labels are not needed.

**An inverse read.** Under Euler's distinct strictly mesoscopic scales, each cut's Gamma shape minus one is the product of its two child sizes. If the shapes are labeled by cut position, they recover the whole ordered hierarchy. Within a block of size $b$, the cut at position $i$ has product at most $i(b-i)$, with equality precisely when its two children cover the entire block. Only the top cut does that. Find it by equality and recurse on each child. This reconstructs which comparisons dominate; it does not reconstruct the numerical exponents or their order across independent branches.

Exact integer replay checked 33,648 placements, including ties, over sizes 2–6 and every weakly decreasing exponent list with entries from 0 through 5. These are placements of scale ranks for checking the finite identity, not a restriction of the asymptotic exponents to integers.
