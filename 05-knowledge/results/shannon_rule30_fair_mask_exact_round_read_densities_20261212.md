# Exact literal read densities for the fair Rule 30 OR mask

Return to the [iid fair characteristic-difference mask](shannon_rule30_characteristic_or_mask_renyi_fibonacci_20261212.md), not the small-noise periodic sources. After the exact entire OR-mask read, the optimal asymptotic mean numbers of extra literal reads per site are
$$
\boxed{\quad 13/32\text{ in one batch},\qquad
13/40\text{ in two batches},\qquad
5/16\text{ with full sequential feedback}.\quad}
$$
Every required decoder works on all compatible inputs, not just high-probability ones. The all-one mask on a ring may be handled separately; its iid probability is exponentially small.

## Two batches: alternation is exactly optimal on every free path

Each free interval of $n$ sites has independent uniformly distributed zero sets (hard-core activity one). Let $F_i$ be Fibonacci numbers. The total number of words is $F_{n+2}$, the unnormalized weight of a zero at $i$ is $A_i=F_iF_{n-i+1}$, and that of zeros at $i,i+2$ is $B_i=F_iF_{n-i-1}$. Use the [maximal-independent first-batch compression](https://github.com/eliottcassidy2000/math/commit/b713a7c462f4de2f0f08c1b52d19cdb9a0d69fc7): adjacent selected sites can be separated by dropping the one with the smaller zero marginal; adding a site unadjacent to the selected sites cannot cost any savings. Conditional on first answers the second batch must read exactly the unqueried sites not pinned by a found zero. Hence minimize reads by maximizing the unnormalized savings
$$
W(I)=\sum_{i\in I}\deg(i) A_i-\sum_{i,i+2\in I}B_i
$$
over maximal independent sets $I$. Their internal gaps are 2 or 3, and their first and last selected sites are within one position of the ends.

There are two exact local comparisons. A 3-gap commutes past a 2-gap *at unchanged score*. And two adjacent 3-gaps can be replaced by three 2-gaps at *strictly increased score*. Here are algebraic certificates. Put $z=\varphi^{-2}$, $r=-z$, and $C=\varphi^{n+1}/5$. Binet gives
$$
A_i/C=1+r^{n+1}-r^i-r^{n-i+1},\quad
B_i/C=z(1+r^{n-1}-r^i-r^{n-i-1}).
$$
For swapping gaps (2,3) and (3,2) starting at site $i$, the coefficient multiplying $r^i-r^{n-i-4}$ in the change divided by $C$ is $2r^2(r-1)+z(1-r^3)=0$, using $z^2-3z+1=0$. For replacing (3,3) by (2,2,2), the left and reflected boundary coefficients both vanish by $z-2z^2-z^3-2z^4+z^5=0$. The remaining gain is $C(2-3z)(1-r^{n-1})>0$ whenever such a span exists. Thus at most one 3-gap remains. Commute it to the left. If the first selected position is 1, replace the prefix $(1,4)$ by $(2,4)$ at zero cost, since $2A_2-A_1-B_2=0$. If it is 2, replace $(2,5)$ by $(1,3,5)$, with positive gain $2F_{n-3}+F_{n-4}$. So a full parity class is optimal.

At even $n$ reflection ties the two. At odd $n$ the odd-position class wins (apart from the trivial singleton). Indeed write $U(x)=\sum_{i\ge1}F_i x^i=x/(1-x-x^2)$ and $O(x)=(U(x)-U(-x))/2$. The generating function of odd minus even savings is $x^3/[(1-x-x^2)(1+x-x^2)]$, obtained by replacing $O$ by $-U(-x)$ in the formula below and subtracting the common endpoint terms. Its odd coefficients are positive, since its denominator is $(1-\varphi^2x^2)(1-\varphi^{-2}x^2)$. The maximum savings generating function is
$$
W(x)=(2/x-x)O(x)U(x)-U(x)-O(x).
$$
The first term is the vertex contribution minus the two-gap overlap; the last two terms subtract the left and right endpoint overcounts. Thus $W(1/2)=26/5$.

## Sequential feedback: sweep from an endpoint

An endpoint sweep reads every zero and skips its next neighbor, if there is one. Inductively, after any first query, the residual components are independent free paths, hence can be swept outward from that first position. If the first query is at an interior site $i$, this policy skips the number of zeros plus the indicator of a zero at $i$, minus the indicators of zeros at the two far endpoints. An endpoint-first sweep skips the number of zeros minus only the indicator at its far endpoint. The endpoint has at least as large a zero marginal as any interior site, since $F_n=F_iF_{n-i+1}+F_{i-1}F_{n-i}$. Hence the endpoint sweep is optimal at each induction step.

If $C_n$ is the total optimal sequential query count over the $F_{n+2}$ words, it follows that $C_n=F_{n+2}+C_{n-1}+C_{n-2}$, with negative and zero indices valued zero. Its generating function is $(2x+x^2)/(1-x-x^2)^2$, which at $x=1/2$ equals $20$.

## Average over the random mask

Between consecutive zero mask edges the distance $\ell$ has probability $F_{\ell-2}/2^\ell$ for $\ell\ge3$ (and probability $1/2$ at $\ell=1$), with mean distance four. A gap of length $\ell=n+4$ has $n$ free sites. Therefore a total cost profile $T_n$ over the $F_{n+2}$ words gives an average density $\sum_{n\ge1}T_n2^{-n}/64$, because the Fibonacci factor from the gap probability cancels the conditional normalization. For one batch the baseline is $13/32$. Two batches subtract $W(1/2)/64=13/160$ from that baseline; the sequential cost is $20/64=5/16$. This argument also gives the large-ring expected limit by truncating long gaps, which have an exponential tail.

Replay compared the parity batch with all 8,190 first batches across widths 1–12, and compared the endpoint recurrence with all 136 first moves across widths 1–16. The limiting constants concern an iid fair input row and do not assert the same policy or values for the equal-noise near-periodic source.
