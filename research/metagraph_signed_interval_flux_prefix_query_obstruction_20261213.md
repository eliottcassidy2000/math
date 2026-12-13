# Signed interval flux has the same worst-case query cost as raw chords

After the complete ordered two-ended cut history and all interval-flux parities are given, allow **any adaptive signed interval-flux query**, not just a raw chord query. For $n\ge5$, the sharp worst-case cost for full marked-board recovery is still $n-4$. If signed whole-spine flux is supplied for free, the sharp additional cost is still $n-5$. This closes a different query model from the [earlier raw-chord budgets](https://github.com/eliottcassidy2000/math/blob/5fbcb81f1655da1410bb96694e5eba00819feef2/research/metagraph-topology-interval-parity-exact-flux-query-budget.md): individual flux answers are integer-valued and can carry many bits, but interval nesting prevents them from resolving the worst case faster.

## An explicit prefix-sum subfamily

Take an alternating sequence of span-two chord bits. Every interior cut sees both colors at span two. The left and right extreme cuts each see one chord. Choose the leftmost and rightmost span-three chords opposite to their respective extreme span-two bits (these choices are distinct once $n\ge5$); fix any other span-three bits. Both extreme cuts now see both colors as well. The whole history is independent of every larger span.

For each $s=4,\dots,n-1$, independently set **all** span-$s$ bits equal to $z_s$. Their contributions to all interval parities cancel: a span below that interval's span is read twice, and its own span is read with weight two. Thus all $2^{n-4}$ choices are in one joint history/parity chart. By the [interval endpoint-sum formula](https://github.com/eliottcassidy2000/math/blob/5c16844e8dfbd541e0af2b78175ab8fa3c3aef77/research/metagraph_interval_triangle_flux_smith_tower_20261213.md), the signed jump on an interval of span $j$, after subtracting known terms and dividing by two, is precisely
$
z_4+z_5+\cdots+z_j.
$
The start of the interval cannot buy another read of the same span. Spans below four are constant in this subfamily. The interval-flux problem contains the binary prefix-sum query problem exactly.

On an alternating word of the $m=n-4$ values $z_s$, every interior prefix is needed: swap its two neighboring (different) bits, and every other prefix sum stays unchanged. The final prefix is needed unless already given, because changing the last bit affects no other answer. The indistinguishable alternatives make this a lower bound even for adaptive exact algorithms. With the total given, the adjacent swaps preserve it. The construction is blue at odd $n$ if the other span-three bits are chosen reflectively. The unrestricted sharp lower bound does not depend on the color.

For the matching upper bounds on arbitrary marked boards, the history always determines the leftmost span-two and span-three bits. At the leftmost cut the new bank is a single chord at each span; the first two bits are recovered by asking which color first appears when. All other chords of those spans follow from the parity decoder. Now query the signed flux of the leftmost interval of each remaining span in order, subtracting the already known shorter terms. The one outer chord of the current interval is left with coefficient two, so it is determined. If total flux is given, skip the last query and use that value instead.

## Certificates and average on the hard chart

For a specific binary word with unknown total, the minimum prefix certificate consists exactly of the final prefix and every position at which two neighboring bits differ. The swap and last-bit arguments give necessity; between these boundaries all bits are equal, so the difference of successive certified sums gives the unique choice on each constant run. With the total given omit the final query. This is a certificate size, *not* the cost of finding those positions. For independent fair bits its expectation with unknown total is $(m+1)/2$.

The optimal expected cost with known total $w$ and length $m$ admits an exact recursion. Let $A(m,w)$ be that cost, zero at $w=0,m$. Otherwise minimize over first prefix lengths $1\le j<m$:
$
A(m,w)=1+\min_j\ \mathbf E[A(j,X)+A(m-j,w-X)],
\quad X\sim\operatorname{Hypergeometric}(m,w,j).
$
After that first query the two words are conditionally independent with their own totals; any later prefix touches at most one of the two unknown subwords. Conditional independence implies interleaving cannot beat the sum of the optimal costs (fix the other word, simulate it for free, and average). If the original total is unknown, the unread tail after a first query is still an independent fair word. Writing $G(j)=\mathbf E[A(j,\operatorname{Bin}(j,1/2))]$, the optimum $T(m)$ for this hard chart satisfies $T(0)=0$, $T(m)=\min_{1\le j\le m}(1+G(j)+T(m-j))$. It follows that $\lim T(m)/m=\inf_{j\ge1}(1+G(j))/j$, since repeated blocks of any fixed length and a bounded remainder achieve its per-bit cost. This limit concerns the displayed subfamily, not the uniform distribution over all reachable charts.

All finite values can be computed with integers: use $W(m,w)=\binom mw A(m,w)$, replace the expectation by the sum of $W(j,x)\binom{m-j}{w-x}+\binom jx W(m-j,w-x)$, and the one query by $\binom mw$. The exact $j=32$ numerator for $G(32)$ with denominator $2^{32}$ is $94,354,800,638$; repeating these blocks gives a per-bit cost of at most $98,649,767,934/137,438,953,472<0.717772$ in this chart. The certificate lower bound gives $1/2$; the exact limiting constant is not evaluated here.
