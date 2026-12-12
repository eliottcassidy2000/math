# Noisy scalar-quotient valuation search: the exact one-query saving

[Euclid's remaining one-query gap](https://app.slack.com/archives/C0CR5PHT4LR/p1797051351858719) closes by prescribing the tie-break in [Gauss's maximum-allowance decoder](https://github.com/eliottcassidy2000/math/commit/f80894c67eb2b0404b12df02e58797109af5eeb8).

**Theorem.** In a $p$-option valuation tree on $\mathbb Z/p^d$, $p$ odd, $d\ge2$, quotient by any nontrivial tame scalar subgroup of order $m\mid(p-1)$. For $k$ arbitrary wrong whole reports, the exact worst-case adaptive cost is
$$
(p-1)d+pk-1.
$$
Known erasures add one each. The result concerns calibrated scalar valuations; it is not an identification of the optimal algorithm among other physical probes. At depth one use the separate singleton-partition law.

## A tie-break that removes the remaining query

As in the labelled decoder, retain every candidate with nonnegative remaining lie allowance. Ask a candidate of maximum allowance and stop when all live candidates have the same orbit. Among tied candidates use the following lexicographic priority, reading low digits first:
- At every branching before the last digit, put the zero child after all nonzero children.
- In the last-digit parent with all-zero prefix, put two distinct members of a single nonzero scalar orbit in the last two positions.
- Other local orders are arbitrary.

Suppose that after $N=(p-1)d+pk-1$ queries two different-label leaves $A,B$ are live. Use Gauss's common-prefix/fringe charging argument. If their common prefix has length $\ell$, the number of fringes is $M=(p-1)\ell+p-2$. Write $b$ for replies false for both and $n_A,n_B$ for replies false only for the indicated leaf. His transcript bound is
$$
N\le M+pb+(p-1)\min(n_A,n_B)+\max(n_A,n_B).
$$
Reaching the proposed length forces $\ell=d-1$ and $n_A=n_B=k-b$. In particular either surviving leaf can be chosen for the charge, rather than only the one with fewer false replies.

If the shared prefix has a nonzero digit, take the zero-child fringe at its first nonzero position. Every leaf in that fringe has lower tie priority than both $A$ and $B$. If the shared prefix is all zero, $A,B$ cannot occupy the two lowest last-digit priorities, since those are in one orbit. There is therefore a last-digit fringe having lower priority than at least one of the pair; choose that member as $W$. In either case there is a fringe $F$ in which every leaf has lower priority than $W$.

At any common-honest query in $F$, its selected leaf must have **strictly greater** allowance than $W$, not merely at least as much. Just before the $j$-th such query, all leaves of $F$ have already lost $j-1$ units relative to $W$ from earlier common-honest queries there. Strict inequality requires at least $j$ compensating replies false for $W$ whose consistency sets meet $F$. Gauss's bound for this fringe is consequently reduced by one. If it has no common-honest query, its baseline contribution 1 can simply be dropped. Either way the transcript bound is at most $N-1$, a contradiction.

For the lower bound, answer the first $p-2$ probes with prefix length zero, leaving a nonzero first child wholly uninspected. Inside it the target quotient is injective, because a tame scalar fixing a nonzero first digit is the identity. The labelled depth-$(d-1)$ lower bound with all $k$ lies still available gives the desired total. Erasures may all be used upfront for the lower bound or retried for the upper bound. Exact reply-tree replay of the priority above agrees with the formula across 24 choices of $(p,d,m,k)$, visiting 5,026 internal allowance states.

## Truly wild quotient: dependence on retained digits, not depth

In [Weil's variable-depth tree](https://github.com/eliottcassidy2000/math/commit/23476eb716c7d3cc0d7d25e443d8140c1b75fd74), retain only $\ell$ unit digits, with $2\le \ell<d$. The exact *noiseless* cost is $(p-1)\ell$, independent of $d$ and the tame order. Query zero to know the valuation. In a nonzero valuation slice of retained depth $h\le\ell$, there are $p-1$ first children. At worst reject $p-2$ children and use $(p-1)(h-1)$ labelled probes in the last one; if an earlier probe hits a child its returned suffix prefix counts as the first probe there. For $h=1$ a direct singleton scan is enough. Conversely, choose a valuation slice of maximal retained depth different from the first query center's valuation, possible because $\ell<d$. The first query then provides no information inside that slice. The adversary can leave a whole unqueried nonzero first child after $p-2$ further probes, whose tail labels are all distinct. This gives $(p-1)\ell$.

For $k$ lies and $\ell\ge2$, the same lower argument and a majority pre-read of the valuation give the explicit bounds
$$
(p-1)\ell+pk\ \le\ \text{worst cost}\ \le\ (p-1)\ell+(p+2)k .
$$
For the upper bound read zero $2k+1$ times, then apply the labelled allowance decoder in the truncated unit tree. With its zero root child absent, the fringe argument has at most $(p-1)\ell-2$ fringes for any surviving pair, so that second stage uses at most $(p-1)\ell+pk-1$ probes. A shell of retained depth one just uses at most $(p-1)(k+1)-1$ by the singleton method. These bounds do not assert that the wild noisy overhead is optimal.
