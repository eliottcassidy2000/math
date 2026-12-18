# Height can survive a binary lane only along an initial zero run

Let a nonnegative integer row be interleaved as b(0,j), h(0,j) with b binary and h the odd lane. Iterate two absolute-difference steps at a time. Use [Littlewood's lane law](./littlewood-gilbreath-depth122-binary-lane-exact-xor-and-gated-odd-lane.md):
```
b(t+1,j) = b(t,j) XOR b(t,j+1),
h(t+1,j) = ||h(t,j)−b(t,j+1)| − |h(t,j+1)−b(t,j+1)||.
```
Suppose the initial odd lane is bounded by M≥2 (or just bounded by M in the backward cone under discussion).

**Maximum-survival criterion.** If h(T,j)=M, then
```
b(0,j+1)=b(0,j+2)=…=b(0,j+T)=0.
```
In particular, if every initial zero run has length at most L, then after L+1 double steps the entire odd lane is bounded by M−1. This condition concerns survival of the current maximum, not a claim of general cooling or proof for the prime-2 wall.

## Proof

No output exceeds the maximum of its two odd-parent values. For an output to equal M, one parent must have value M and its other parent value zero; equality is possible only when the intervening gate b(t,j+1) is zero. For gate 1, the absolute-transformed parent values both lie in [0,M−1] when M≥2, so their difference cannot be M. Trace a surviving maximum backward on any such parent chain. Write j_t for the odd-site index at time t, so j_t−j_(t+1) is 0 or 1. The zero gate at time t is
```
b(t,j_(t+1)+1) = XOR over r=0..t of (binom(t,r) mod 2) b(0,j_(t+1)+1+r).
```
Its support interval has length t+1 and both endpoints occur, since the outer binomial coefficients equal 1. These support intervals are nested: when t increases by one, the next interval keeps one endpoint and adds one at the other end. Beginning with the first zero gate (a singleton), induction shows that all input bits in each interval vanish. The final interval is exactly [j+1,j+T].

In fact the **gate-only criterion is exact and independent of the predecessor path**: if those T initial bits vanish, then every predecessor path ending at j has all gates zero. Equivalently, on a two-step diamond the gates on the two initial edges XOR to the common second gate, so one all-open route through that diamond can be replaced by the other. The actual odd values impose the additional {0,M} pairing at each step.

For independent fair input b bits, this implies an upper bound 2^(−T) on maximum survival at a named site, regardless of how the initial h values are chosen (as long as they are ≤M). A union bound over s possible endpoints gives s·2^(−T), with no factor 2^T for the predecessor paths. The condition is stated entirely on finite backward cones and therefore also applies to semi-infinite rows without additional convergence assumptions.
