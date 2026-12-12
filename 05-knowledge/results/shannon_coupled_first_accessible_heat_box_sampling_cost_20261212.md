# The smallest reachable coupled-win box is still sparse

This complements [the spatial spacing law](https://github.com/eliottcassidy2000/math/commit/5281954243f9e9476169599ea1925758933f537d), [single-address local time](https://github.com/eliottcassidy2000/math/commit/7f49d79877532851797301e5dbc3e72a3700135a) and the [finite marked visit-count law](https://github.com/eliottcassidy2000/math/commit/0b215b636ef190e4ea80c2a7260f148bc8c6339d). It distinguishes finding the first box that contains a win from locating a win by random probes inside that box.

Fix a four-orbit prime p, h=(p−1)/4, Q=h+1. For a cutoff N in [0,p^n) let l_* be the least suffix length whose aligned p-adic box contains a strict coupled win. Let C_* count the wins in that box. For l_*≥3 there are just two cases. The retained prefix has nonzero signed debt b, and
```
a=l_*−|b| is either 0 or 1.
```
In case a=0 a winning suffix hits the missing sign band every time. In case a=1 it hits that band except for exactly one neutral state. In particular
```
log_p(C_*) = l_* log_p Q + O_p(log(l_*+1)).
```
Thus the smallest accessible box is not dense: its winning proportion is (Q/p)^l_* up to polynomial factors, despite having a simple explicit completion.

**Exact counts.** Write T for the missing band of size h and Z for the neutral set of size 2h. With s the last prefix state, put A_T=h+1_(s in T), A_Z=2h+1_(s in Z), and l=l_*.
```
a=0: C_* = A_T Q^(l−1).
a=1: C_* = (A_Z h + 2h A_T) Q^(l−2)
              + (l−2) A_T (2h) h Q^(l−3).
```
One may pick any next state with one digit choice, plus one extra digit exactly when preserving that state. Hence entry to T from outside gives h choices, within T gives Q, and entry to Z from T gives 2h. In the one-neutral case the two endpoint placements give the first term; each interior placement gives the second.

To prove the slack claim, ignore the zero-hit anomaly (which cannot make the first reachable box have l≥3 with the preceding box also requiring more than one digit). Upon increasing suffix length by one, the debt magnitude of the remaining prefix changes by at most one. The slack therefore rises by 0, 1 or 2. At its first nonnegative value it is 0 or 1. In particular a suffix cannot contain an extra pair of opposite signs, which would cost two additional slots. Nonzero prefix debt already guarantees that the final zero score is a strict win.

**Joint law: interval size and search cost share the same fluctuation.** For a uniform cutoff let Delta_n be its ordinary distance to the nearest strict win in the n-digit range. The alignment size l_* and log_p(1+Delta_n) differ by O_P(log n). The ordinary distance is bounded by the containing box length. In the other direction, if l_*−log_p(1+Delta_n)≥r, a win must be outside the aligned ancestor of suffix length l_*−1 (that ancestor is empty), so N is within p^(l_*−r) of its boundary. Summing over possible l_*≥r bounds this probability by 4n p^(1−r); choose r a sufficiently large multiple of log_p n.

By the prefix central limit argument, l_*/sqrt(n) tends to |Z_0| with Z_0 normal of variance (p+1)/(2(p−1)); in particular l_*≥3 with probability tending to one. Uniform sampling with replacement inside the smallest box has conditional mean number of tries p^l_*/C_*. Therefore
```
[ log_p(1+Delta_n), log_p(p^l_*/C_*) ] / sqrt(n)
  ⇒ [ |Z_0|, log_p(p/Q) |Z_0| ].
```
The two logarithmic costs are coupled, not independent. The random-search burden is exponential on a sqrt(n) scale while the explicit prefix-completion algorithm takes only O(n) digit operations. This is a statement about random uniform probing in the smallest aligned window, not a lower bound for algorithms permitted to read the prefix state.
