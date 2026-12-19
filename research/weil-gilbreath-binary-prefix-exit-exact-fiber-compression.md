# Exact early exit for integer cooling fibers

Extend the [five-launch exact fiber calculation](https://github.com/eliottcassidy2000/math/blob/9c88d1f566ebba61a22b4e0cc2451c265f0f0f72/research/gilbreath-five-launch-exact-fiber-cooling-999983.md). An integer prefix of width k drives an arbitrary reachable set F of last heights. Suppose at time t the particular prefix is already binary, and the future external boundary is binary. We need not wait for all other prefixes to cool. This fiber can be removed from the expensive integer propagation at once, while preserving *exact* worst-height and cooling-time answers.

Indeed the prefix remains binary. If C is the number of ones from its last slot driven into the follower between t and the desired horizon, the follower map is
```
f_C(x) = x-C              (x>C),
         (x-C) mod 2      (x≤C; residue in {0,1}).
```
Thus for M=max F, the condition that every follower is binary is exactly C≥max(0,M−1). If it fails, M itself is an exact reachable witness (not merely an interval-hull witness). This reduction uses only M, even if F has holes. For exact minimum and maximum **in each final parity**, store the two endpoints of each initial parity class instead. On a fixed parity the displayed map is monotone, and the final parity is the initial parity shifted by C mod 2. Four endpoints are sufficient even if full fiber equality still requires more information.

## Batch exit table for a common horizon

For each time t and binary prefix state p∈{0,1}^k, compute the state at t+1 by the exact within-row XOR recurrence with the observed external bit. Let e(t,p) be the last bit of that new prefix. Then the number of future pulses to horizon T is computed offline by
```
C(T,p)=0,
C(t,p)=e(t,p)+C(t+1,p_next).
```
There are at most (T+1)2^k table entries, with O(k) simple XOR steps per transition. Each active integer fiber that reaches a binary prefix now submits one threshold query, storing a predecessor if the witness is needed. For exact earliest date rather than a fixed horizon, the same time-state graph permits a next-pulse pointer and binary lifting in the required number of pulses. No assumption is made that the external binary word is constant or periodic, or that every binary state is reachable. The real five-launch census need not be rerun to prove the reduction; its measured improvement is not claimed here.

The branchwise exit is not valid before the external driver is binary or before the specific prefix has cooled. For example a feeder value 2 can send 0 to 2, while sending 2 to 0: taking only the maximum is then generally not exact. This is the mathematical reason to switch representations *per branch and on entry*, rather than treating a coarse interval hull as exact from the start.

Independent finite check: 956 mixed-boundary and arbitrary-fiber tests that reached the binary-prefix regime produced 74,527 horizon comparisons. The exact paritywise endpoints agreed with direct replay on each.

Atlas lenses: [exact/partial readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) separates full membership from endpoint certification; [shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) retain the date along with the prefix state; [local/global update](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) contracts the remaining trajectory to a pulse count. This only sharpens finite certificates with known boundary data.
