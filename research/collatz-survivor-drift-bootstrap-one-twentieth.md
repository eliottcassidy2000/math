# A two-pass occupancy bootstrap improves the survivor exponent to 1/20

For a positive seed n with no contracting coefficient prefix, retain the notation of the [sliding-window drift argument](https://github.com/eliottcassidy2000/math/blob/31d22086f81fa009b77e9a516ededcf80cc199f4/research/collatz-survivors-must-build-logarithmic-drift.md): x_i=T^i(n), d_i=(number of odd steps before i)log₂3−i, α=log₃2, and assume all d_i≥0. Then for all sufficiently large N (depending on n),
```
  max_{i≤N} d_i > (log₂ N)/20;
  max_{i≤N} x_i > n N^(1/20).
```
This remains a necessary growth condition on coefficient survivors, not a proof that positive ones are absent.

Suppose along unbounded horizons N the maximum drift is at most c log₂ N for c=0.05. Put Z_i=x_i2^(−d_i). The exact update of Z_i has increments either 0 or 2^(−d_i)/3; hence Z_i≤n+N/3=O_n(N). Also all x_i are distinct, as in the cited argument: a positive periodic orbit must have contracting coefficient over its period, which eventually forces a negative prefix drift.

Here is the feedback step. If Z_i=O_n(N^s) throughout the current horizon, split indices at d_i=b log₂ N. High indices contribute O(N^(1−b)) to the sum of increments of Z. Low indices satisfy x_i=O_n(N^(s+b)). For a forward window of parity length L=floor((s+b)log₂N), provided it fits before N, its odd count is at least α(L−b log₂ N), since d_(i+L)≥0 and d_i≤b log₂ N. The bijection from parity words to residue classes mod 2^L, plus distinctness of the x_i, bounds the number of low indices by
```
 O_n(log N · N^((s+b) H₂(αs/(s+b))))
```
when αs/(s+b)>1/2. The last O(log N) indices add at most that many terms. Consequently the new exponent for Z can be any number strictly greater than max(1−b,(s+b)H₂(αs/(s+b))). Notice that this counts *low drift* indices with the one-sided window, not all intermediate seeds with the full drift range.

Starting at s=1 and b=0.015, the entropy exponent is <0.9713 and 1−b=0.985; use s=0.986. Then b=0.022 gives exponent <0.9678 and 1−b=0.978; use s=0.979. These bounds hold uniformly for i≤N, since the sum through any i is bounded by the sum of nonnegative increments over the horizon. Now x_i=O_n(N^(s+c)). Repeat the sliding-window count on *all* indices with L=floor((s+c)log₂ N). Their odd count is ≥α(L−c log₂ N), giving at most O_n(log N · N^E) possibilities with E=(s+c)H₂(αs/(s+c))<0.9990. This is o(N), contradiction. Finally x_i≥n2^d_i. The displayed inequalities can be certified by using α≥0.6309297 (entropy decreases above 1/2) and the rational series for logs in the cited note.

The improvement comes from charging high-drift rows by their small contribution to additive carry, while charging low-drift rows by shared window occupancy. Neither charge on its own gives the new exponent.
