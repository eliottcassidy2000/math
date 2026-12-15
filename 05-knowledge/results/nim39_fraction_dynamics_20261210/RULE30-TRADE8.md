# An unconditional Rule 30 tradeoff for bursts of center mismatches

This uses the [opposite-end strip bound](RULE30-RETURN8.md) and its [finite certificate](rule30_return8.py). Let $a$ be **any** initial row having a leftmost live site $\ell$, let $p>0$ be fixed, and observe column $x$ starting when that left edge reaches or passes it, at $T_*=\max(0,\ell-x)$. Put $d=x-\ell+T_*\ge0$. On the next $N$ dates, numbered $0,\ldots,N-1$ from $T_*$, mark a site whenever its values there and $p$ ticks later disagree.

Let $M$ be the maximum number of simultaneous marks strictly east of $x$ during those dates. It may be infinite. Cover the **dates marked at $x$** by any $J$ disjoint integer intervals of total length $B$. These can include unmarked dates. In particular $J$ can be the number of bursts of consecutive marks, and $B$ the total number of marks at $x$.

**PROVED.** At lag two, with $C=8389/512$, one has
$$
 \log_2 N \ \le\ J+
          \max\big\{\log_2(1+d+B),\ M/C\big\}
          +O(\log\log(N+4)).
$$
The implicit constant is independent of the seed, site, onset and cover. For the actual single seed at the center, if $B_2(N)$ counts lag-two mismatches and $M_2(N)$ is the eastern peak, choosing separate singletons gives
$$
             B_2(N)+M_2(N)/C\ \ge\ \log_2 N-O(\log\log(N+4)).
$$
Indeed when $B_2(N)\ge\log_2 N$ this is automatic, and otherwise $\log_2(1+B_2(N))=O(\log\log(N+4))$. If the center is piecewise alternating with at most $N^{1-\delta}$ exceptional dates in $o(\log N)$ intervals, the first inequality forces $M_2(N)\ge(C-o(1))\log_2 N$ for every fixed $\delta>0$.

## Finite inequality and proof

Use the notation of the strip bound, setting $p=2$, $H>242$, $s=1000H^2$, and
$$
 c_H=\frac{C\,2^{18}}{H}\left\lfloor\frac{H-242}{2^{18}}\right\rfloor .
$$
For every positive $m$ with $M<c_Hm$,
$$
 N \ \le\ (2^{J+1}-1)\big(d+2(2s+3)(2^m-1)+4+H\big)
       +2^J B.                                                       \tag{1}
$$
Indeed a clean interval of dates starting at $T$ of length $n$ has last date $T+n-1$. Relative to the restarted time and site the leftmost position is $-d$. If
$$
          T+n-1\ \ge\ 2(T+(2s+3)(2^m-1)+1)+2+d+H,
$$
the separated marks and opposite-end charges force $M\ge c_Hm$ by (1) and (2) of the [strip proof](RULE30-RETURN8.md). Thus the next date after any clean interval is at most twice its start plus the parenthesis in (1). For a covering interval just add its length. Starting at date zero there are at most $J+1$ clean intervals, with each covering length at most doubled $J$ times, proving (1).

Set $H=\lceil\log_2 N\rceil$ for large $N$. If $M\ge C\log_2 N$ there is nothing to prove. Otherwise $c_H=C-O(1/H)>0$ and $m=1+\lfloor M/c_H\rfloor=M/C+O(1)$. Taking logarithms gives the claim. The same argument works with any fixed positive coefficient at any fixed lag for which sufficiently wide strips on both sides of the analysis have that lower mean. In particular if the speed-one interface of the [all-lag alternative](RULE30-RETURN8.md#all-fixed-lags-and-the-exceptional-interface) is excluded, every fixed positive coefficient works asymptotically.

## A peak with no temporal assumption

For a nonempty finite seed there is also an unconditional **whole-row** lag-two peak at least
$$
                C\log_2 N-O(\log\log(N+4)).
$$
To see this directly, let $r$ be the rightmost initial live site. Use the full moving frame at addresses $k\ge1$ corresponding to physical sites $r+3+t-k$ at age $t$. These include every possible lag-two discrepancy. Addresses through $w=r-\ell+5$ cover all marks at age zero. Restrict to the suffix beyond $w$ and renumber from one. Its first two toggles are free and every other change needs one of the preceding two old marks, exactly as in the packing lemma. At age $t>0$ the current row and the row two ticks later differ at $\ell-t-2$, of renumbered address $2t$. Choose $t=N-H-1$ and the largest $m$ with $(2s+3)(2^m-1)<2t$. Packing and the same disjoint interval charges apply, without requiring the intervals to lie east of any fixed column. Here the assumption that the seed is finite supplies the empty initial suffix. The stronger location requirement strictly east of the center is where the burst cost in (1) enters.

The estimates control a disjunction. They do not force lag-two center disagreements alone, still less disagreements at every lag, and do not resolve any [Rule 30 prize](https://rule30prize.org/).
