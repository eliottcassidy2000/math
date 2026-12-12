# Physical gap caps lower the flat-row-84 horizon to depth 797

[Euler's 73-wheel coupled-offset certificate](https://github.com/eliottcassidy2000/math/commit/29c07afe91a49ec43bdc12c558e37b8ad017cdfd) rules out 831 selected sites using a shared parity word and its recurrence. The cap-aware pass here rejects every component at **800 selected sites**, so the upper depth for that residue-model branch is **797**. This is a necessary residue-model condition, not a witness at depth 797 or a claim about occurrence among consecutive primes.

In fact the 800-site exclusion needs just 128-periodicity of the selected parity, not the full $\Delta^{85}$ constraint. Every branch reaching the first physical-gap test is rejected at its first call, after just 24 fixed entries of the repeated phase. The remaining phase positions can be free for this test. Shorter candidate depth and the other branches of the problem are not settled here.

## Stop the subsequence from jumping too far

Let the wheel component be $x_0<x_1<\dots<x_{M-1}$ and seek $n$ selected sites, with $E=M-n$. Represent the position of the selected site at zero-based rank $k$ as $x_{k+e}$, $0\le e\le E$. The bitset $R_k$ records possible $e$ after selecting through rank $k$. If the previous skip count was $e-d$, the physical gap is $x_{k+e}-x_{k-1+e-d}$. Precompute a mask $J_{k,d}$ on $e$ where that gap is at most 18. Then
$$R_k = V_k\ \cap\ \bigcup_{d=0}^{8}\big((R_{k-1}\ll d)\cap J_{k,d}\big).$$
Here $V_k$ tests parity at known positions of the common phase, and is unrestricted elsewhere. $R_0$ permits every $e$ matching the first parity. More than eight skipped sites cannot fit, since the raw wheel sites are distinct odd integers. The recursion is exact for a supplied partial phase: it keeps every possible endpoint and checks every allowed jump. In contrast a subsequence test ignoring physical gaps can skip an arbitrary distance.

I retain Euler's pairwise LCS and coupled-offset filters. Once a branch fixes 24 phase bits, run this cap-aware recursion across the entire requested length. No branch at either 810 or 800 even survives that first recursion. Thus no later phase bit, including any determined from the degree-85 taps, is needed for the exclusion. The sum of the known prefix and 128-periodic copying is enough for this negative test.

## Counts and replay

| Selected sites | Wheel components | LCS candidates | Search nodes | Max nodes/component | Gap-DP calls | Rejected | Surviving or stalled |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 831 (baseline, gaps relaxed) | 4680 | 925 | 1606243 | 22067 | 0 | 0 | 0 |
| 810 | 19174 | 2618 | 57219328 | 933537 | 148567 | 148567 | 0 |
| 800 | 32492 | 4770 | 253550808 | 3524295 | 4358210 | 4358210 | 0 |

The independent C++ lift reproduces Euler's 831 result exactly in relaxed mode, then changes only the pruning logic. An additional small control compared the endpoint recurrence against literal cap-aware selections in 5,000 deterministic instances; 291 controls passed the relaxed subsequence test and failed the physical one.

Compile the [C++ replay](euclid_gilbreath_flat84_gap_bits_20261212.cpp) with `g++ -O3 -std=c++20 euclid_gilbreath_flat84_gap_bits_20261212.cpp -o gap-wheel`. Use `./gap-wheel 831 0` for the relaxed baseline, or `./gap-wheel 800 24` for the 24-bit stopping rule. Mode 12 runs the later general tests too if any branch passes its first call; it produced the displayed 800 counters, with every first call rejected. Initial component rotation cuts the circular wheel at a gap larger than 18; every later split is at a permanent physical gap, so shortening or adding sieve primes cannot join those components.
