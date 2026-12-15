# Translate the final odd stage before counting its prime switches

**PROVED using the inherited analytic estimates below.** Let $g_i=(p_{i+1}-p_i)/2$ for the odd primes from 3, $A(t,x)=(D^t g)_x$ with $D$ adjacent absolute difference, and let $x$ range over a fixed bounded set of columns. Suppose a target $A(n,x)\ge2$ has a [positive chain](GILBREATH-SWITCH-RANK.md) whose last stage ending at odd height starts at depth $T$ and ends at depth $E$. Let its endpoint height be $q$. Thus $q\ge3$, and all stages after it, if any, end at even heights. Write $L$ for the left column of this stage. Its positive base is $A(T,L),\ldots,A(T,L+E-T)$.

For each sufficiently small fixed $\epsilon>0$ there is $c_\epsilon>0$ such that for all sufficiently large $n$, if
$$
                        T\le\exp(c_\epsilon\log n/\log\log n),        \tag{1}
$$
then this **one base** contains $\gg_\epsilon n^{13/15-\epsilon}$ switches of parity whose entire supporting triangles from row zero through the switch outputs at $T+1$ are mutually disjoint. The outputs are odd multiples of $q$. Each pays a positive smaller parent on its own winner path at the switch. Thus even with unrestricted lifts there are that many distinct actual top winners of height at least $q+1$. The same lower bound on distinct top origins holds for **every** choice of one representative per run of even entries, and separately for every choice per run of odd entries.

On a $\{1,4\}$ base ending at three these are actual switches to three. The estimate excludes a single merged ancestor, or even $O(n^{13/15-2\epsilon})$ common sources, in (1). Unlike the [finite switch panel](GILBREATH-SWITCH-BLOCKS.md), it has no fixed numerical cutoff in $T$. The permitted growth of $T$ in (1) is subpolynomial.

## The two inherited inputs

We use the following statements with their original hypotheses. No estimate about the size of gaps near a selected source is needed.

* [Logarithmic mismatch](GILBREATH-LOG-MISMATCH.md) gives, for any fixed $\eta>0$ sufficiently small and every $1\le P\le N^{1-\eta}$, at least $\gg_\eta\log N$ disagreements between the gap bits $g_i\bmod2$ and $g_{i+P}\bmod2$ in the first $N$ gaps. The same note gives a disagreement with both gaps inside every sufficiently large prime-value interval $[X,CX]$ at all $1\le P\le X^{1-\eta}$, for a fixed $C>1$.
* [Deep parity markers, assertion 2](GILBREATH-DEEP-MARKERS.md#results-on-actual-primes), using the analytic inputs cited there including a preprint, gives the following **packing**. Fix small $\eta>0$ and a positive fraction $\lambda$. Every block of at least $\lambda N$ among the first $N$ gaps contains $\gg_{\lambda,\eta} N^{13/15-\eta}$ disjoint blocks of width $w=\lceil N^{2/15+\eta}\rceil$. In each block, every cut at depth at most $\exp(c_\eta\log N/\log\log N)$ contains both parities. A cut uses only entries supported wholly in that block. The input allows exceptional individual indices. It does **not** say that every block of width $w$ has a marker. Partitioning a linear-width interval into $w$-blocks loses only $o(N)$ sites in blocks containing exclusively exceptional indices.

## Period and translation

Put $\Delta=1+S$ over $\mathbb F_2$, with $S$ forward shift. Then $A(t,\cdot)\bmod2=\Delta^t(g\bmod2)$. At the end of the designated stage the binomial interpolant for the **gap bits** on the $E+1$ gaps starting at $L$ has degree at most $E$. Every later stage has constant base parity by the difference gcd identity. Thus the old interpolant remains exact on the enlarged interval. Indeed, if a later stage starts at depth $r\ge E$, its base has zero adjacent XOR, so $\Delta^{r+1}g=0$ on the added readings modulo two. Each extra endpoint is determined by its $r+1$ neighbors, and the old polynomial satisfies the same recurrence. Therefore on the entire final interval $[x,x+n]$ the gap bits have degree at most $E$ in this basis.

Take $P$ the smallest dyadic integer $\ge E+1$. Then $\Delta^P=1+S^P$ annihilates the interpolant, so $P$ is a period within $[x,x+n]$, possibly vacuous if $P>n$. In particular
$$
                           E=n^{1-o(1)} .                             \tag{2}
$$
Otherwise $P\le 2(E+1)\le n^{1-\eta}$ along a subsequence for some fixed $\eta>0$. Only $O(1)$ discrepancies in the first $n+1$ gaps could start before $x$, contradicting logarithmic mismatch.

Replace $L$ by
$$
                L'=x+((L-x)\bmod P).
$$
The new interval $[L',L'+E]$ is still in the final cone and lies among the first $N=4(E+1)$ gaps for large $n$. Its gap bits equal the original bits position by position. Thus its row-$T$ parity switches translate exactly to the original stage. **Only parity translates.** Positivity, payment sizes and winners are read back on the original stage. This step avoids assuming that a moving interval of width $E+1=n^{1-o(1)}$ occupies a positive fraction of the first $n$ gaps.

## Packing disjoint payment triangles

Take $\eta=\epsilon/3$ and $\lambda=1/4$. By (2) we may shrink the constant in (1) so that $T$ is within the deep marker range at $N$. Apply the packing to $[L',L'+E]$, selecting every other good block in spatial order. In each, at least one pair of adjacent row-$T$ entries has opposite parity. Its column and its $T+2$ supporting gaps transfer to the original interval. The chosen switch columns there are separated by at least $w$. The full supports are disjoint and $w\gg T+2$. Each corresponding odd output is divisible by $q$ by the [last positive row identity](GILBREATH-POSITIVE-RECORDS.md). Both original parents are positive, so at their comparison the larger parent has height at least $q+1$. Its larger-parent ancestry cannot decrease when traced backwards. This proves the first claim since $N^{13/15-\eta}\ge n^{13/15-\epsilon}$ for sufficiently large $n$.

For arbitrary representatives of the even runs, group their winning ancestors at **any** earlier cut by a cover of column intervals of diameter at most $w/3$. In increasing order of the covering intervals' left ends, assign each ancestor to the first interval containing it. Ancestor order is weakly preserved by comparison, so each nonempty group consists of consecutive representatives. Their row-$T$ positions have diameter at most $w/3+T<w$. Between a group's first and last representatives there can be at most one selected switch, and the two outer run boundaries can add at most two more. Every switch belongs to a group by its even endpoint. Thus at least one third as many intervals are necessary as selected switches, proving in particular the claim for top origins. The same proof works for the odd runs.

## Larger starts in two regimes

Fix $0<\delta<1$ and assume only $T\le n^{1-\delta}$. The period and translation remain valid. On any subblock of the translated interval on which there are no internal row-$T$ switches, one has $\Delta^{T+1}g=0$ modulo two on the corresponding readings. Thus the gap bits there have period $Q$, the least dyadic integer $\ge T+1$, by applying $\Delta^{Q-T-1}$. Conversely any gap disagreement at shift $Q$ forces a row-$T$ switch supported inside that subblock.

1. **PROVED for an early translated column.** If $L'\le n^{1-\delta}$ there are $\gg_\delta\log n$ disjoint paid switches and as many distinct sources up to a constant factor for arbitrary representatives of either parity. This includes a target itself ending at the odd stage, with $L=x$. Indeed fit $\gg_\delta\log n$ separated intervals $[X,CX]$ inside the prime-value band from $n^{1-\delta/2}$ to $n^{1-\delta/4}$. By the prime number theorem and (2) their gap blocks lie inside $[L',L'+E]$. The gaps between successive blocks can be made much longer than $T+2$ by leaving a fixed multiplicative margin between the intervals. Now $Q\le X^{1-\delta/4}$ for large $n$, so the fixed-ratio mismatch gives one switch per interval. Translate back and use the same grouping proof with the minimum spacing in place of $w$.
2. **CONDITIONAL on $\alpha>1/2$ for arbitrary translated columns.** Here $\alpha$ is the supremum of the real parts of the nontrivial zeros of $L(s,\chi_4)$. For any fixed $1<b<1/d(\alpha)$ with $d$ as in the [local mismatch estimate](GILBREATH-LOG-MISMATCH.md#the-stronger-local-statement-off-the-critical-line), the count in part 1 is at least $\gg_{\delta,b}(\log n)^{b-1}$ without the assumption on $L'$. Indeed ranks $L'+\lceil E/4\rceil$ through $L'+\lfloor3E/4\rfloor$ have prime values comparable to $E\log E$ and their extreme prime values have ratio bounded away from one, by the prime number theorem and $L'\le x+2(E+1)$. Pack separated intervals $[Xe^{-\sigma},Xe^\sigma]$ there with $\sigma=(\log X)^{1-b}$, leaving margins of comparable logarithmic width. There are $\gg_b(\log E)^{b-1}$ such intervals. One may leave a whole unused interval of that same width between each two, which contains $\asymp X\sigma/\log X$ primes by the fixed-modulus short-interval estimate used in the local mismatch proof. This exceeds $T+2$ by (2). Again $Q\le X^{1-\delta/4}/2$ for large $n$, so the cited local estimate supplies the mismatches.

**OPEN.** The disjoint triangles constrain separate branches, even when the selected winner eventually meets them. They do not imply that one selected route pays their combined cost. The unrestricted later-start case is still missing, especially when $T$ and $E$ are comparable.
