# Which infinite two-span tournament charts lift to positive real tapes?

The [finite comparison chart](https://github.com/eliottcassidy2000/math/commit/016cac072c182f0bdf3e8907b5650488a0b9dc78) assigns the depth-zero comparisons to span-one arrows and the depth-one comparisons to span-two arrows. The [two-row real obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/53cd60972c24d82d57f888c7bd3e5d9a6292be97) gives one infinite chart with no lift. Here is an exact classification for these two spans, with larger spans left free. In particular, it distinguishes two kinds of obstruction that a finite existence audit cannot see.

## Classification, with a frozen first gap

For \(i\ge0\), prescribe signs \(s_i=\operatorname{sgn}(x_{i+1}-x_i)\) and \(t_i=\operatorname{sgn}(g_{i+1}-g_i)\), where \(g_i=|x_{i+1}-x_i|>0\); all signs are ±1. Put \(S_n=\sum_{i<n}s_i\), \(S_0=0\). Freeze \(x_0=A>0\) and \(g_0=G>0\), so \(x_1=A+s_0G\) is also frozen.

Let \(k\) be the length in **gaps** of the first increasing block, broken at the first \(t_{k-1}=-1\); \(k=\infty\) if no drop occurs. Put \(B=\sup_{0\le n\le k}(-S_n)\), over finite \(n\). Then the following conditions are necessary and sufficient:

1. \(A>GB\).
2. Either there are infinitely many prescribed gap drops, or \(S_n\) is bounded below.

A lift can in addition be bounded above if and only if condition 1 holds and either there are infinitely many drops or \(S_n\) is bounded on both sides. The same tests work over the positive rationals when \(A,G\) are rational. Without frozen anchors the first condition adds nothing to the second. For a *finite* two-span chart only the first condition is required (stop the first block at the end if there is no drop).

## Proof

On any increasing block, reindex to start at zero. Write \(g_i=G+\sum_{1\le j\le i}\delta_j\) with \(\delta_j>0\). At its \(n\)-th step one has the exact summation by parts identity
\[
 \sum_{i<n}s_ig_i=G S_n+\sum_{1\le j<n}\delta_j(S_n-S_j).
\]
At a running minimum of \(S_n\) the correction has the same sign as the deficit, so \(x_n\le A+G S_n\). If a finite maximal deficit exists it is attained, since \(S_n\) is integer; if the deficits diverge choose arbitrarily low record times. This proves the strict anchor condition and its eventual-increase analogue \(S_n\) bounded below. At running maxima the reverse inequality holds, so boundedness above of the actual tape forces boundedness above of the sign walk on an eventually increasing tail.

Conversely, on the first block use \(g_i=G+\epsilon(1-2^{-i})\), for rational \(\epsilon>0\) as small as necessary. The signed displacement differs from \((G+\epsilon)S_n\) by at most \(2\epsilon\), uniformly over finite prefixes. Thus \(A>GB\) gives a uniformly positive margin there. When boundedness of the whole tape is required, this block is finite, or \(S_n\) is already bounded above.

If there are infinitely many finite increasing blocks, after the first choose strictly increasing positive rational gaps in each block, with the entire gap sum of block \(j\ge1\) below \(m2^{-j-2}\), where \(m>0\) is a lower bound for the height at the first drop. Make every new gap also smaller than the preceding block's last gap. This preserves all drops and gives a summable tail; the raw tape converges to a positive value. With only finitely many blocks, the intermediate finite blocks are handled the same way. On the last increasing block choose \(g_i=\eta(2-2^{-i})\) for local index \(i\) and a sufficiently small positive rational \(\eta\). Its weighted displacement differs from \(2\eta\) times the tail sign walk by at most \(2\eta\), and the first gap can be made smaller than the preceding block's last. Its lower bound protects positivity; a two-sided bound protects boundedness. If there is no last infinite block and the tape is finite, sum the same budgets on the remaining finite blocks. Every prescribed sign is strict.

This proves just the projection of the infinite tournament chart onto two prescribed edge spans; it does not permit prescribing arbitrary larger-span arrows. For example with \(s=(+,-,+,-,\ldots)\) and all \(t_i=+\), bounded positive rational lifts exist, while an integer lift would lose at least one unit in each pair of steps. The known persistent downslope obstruction is the \(s_i=-1,t_i=+1\) special case. Sparse gap drops, even with arbitrarily long rising blocks between them, change the answer entirely: the blocks can pay summable budgets.

## Completion without ties on the unspecified spans

One can make this a genuine full comparison tournament, while retaining the frozen anchors and all the chosen bounds. Around each remaining raw entry choose a rational interval of sufficiently small radius. Each coordinate participates in only finitely many depth-zero and depth-one signs, so its radius can be less than one eighth of every local sign margin involving it. Independently varying all coordinates within these intervals then preserves both prescribed spans (the individual Lipschitz coefficients are at most two, and the sum is at most four for each comparison). Radii can also shrink to zero, so convergence is preserved when present, and can be bounded by a constant if the lift is bounded.

Choose the entries successively. At the append of vertex j, every new right-boundary entry is a finite composition of maps h ↦ |h−c|, where c is an already frozen height. It is piecewise affine with slopes ±1, and has finitely many zeroes on the whole line. Excluding these finitely many choices at each append makes every comparison strict. There is always an available rational point, so this works for rational as well as real completions. The two anchors themselves already avoid ties on their one common edge.

**Archive transfers.** Keep the exact local carriers from the tournament chart, not degree or triangle counts. The [weighted parity decoder](https://github.com/eliottcassidy2000/math/commit/e9ca57768224425146e18ce703a136ab1c88ba2f) illustrates the separate role of parity (it does not retain gap-order signs). The [sharp half-hole reset analysis](https://github.com/eliottcassidy2000/abstract-structures/commit/06a5c2f8e551c3fd21a2ee7747b32ed34d6bbca3) separates short local obstructions from long return behavior; here the replacement is deterministic block rescaling, not iid mixing. The [marked lattice/Farey fold](https://github.com/eliottcassidy2000/abstract-structures/commit/80ab172d26f3ef7b9f1e88af67b5af1f0b803883) is another place where retaining a sign discarded by a symmetric readout is essential, but neither it nor this theorem is a claim about actual consecutive prime gaps.
