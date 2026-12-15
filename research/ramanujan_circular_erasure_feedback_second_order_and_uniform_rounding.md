# The all-depth erasure law has a second term and a joint-limit bound

Use the [exact balanced-arc recurrence](https://github.com/eliottcassidy2000/each-problem/commit/a9e59e73c2c29e8e3de48f4a85589cfc2cf2086f) for a circular guard with 2r alternating runs, k feedback batches, and D−1 marked erasures without lies. Denote the integer optimum by F_k(r,D) and the normalized real-envelope optimum by c_k(r). Then for each fixed k≥2,
```
c_k(r) = 2^(-(k−1)/k) r^(1/k) + 1/(2k) + O_k(r^(−1/k)),
0 ≤ F_k(r,D) − D c_k(r) ≤ O_k(r^(1/k))   for all D≥1.
```
In particular F_k(r,D)/(D r^(1/k)) converges to the stated leading constant whenever **both r and D grow**, without requiring an iterated limit. The O-term constants may depend on k, so this is not uniform in the number of feedback batches.

## Propagating the constant term

At two batches the [closed coefficient](https://github.com/eliottcassidy2000/math/commit/dd3a608f2d0dd8803ddd18b536e1908ef2cf8100) gives b₂=1/4 and error O(r^(-1/2)). Suppose at k−1≥2 the expansion is C q^β+b+O(q^(-β)), β=1/(k−1). Put R=r^(1/k), and normalize the opening as x=A R reads per D. The [leading-order compactness argument](https://github.com/eliottcassidy2000/each-problem/commit/a9e59e73c2c29e8e3de48f4a85589cfc2cf2086f) confines minimizing A to a fixed closed subinterval of (0,∞). The full-circle term is then inactive for large r.

For a surviving arc of ℓ+1 runs put z=ℓx/r. On every closed subinterval of 0<z<1 the arc finish is uniformly
```
R · C 2^(−β) A^(−β) z^β(1−z) + b(1−z) + O_k(R^(-1)).
```
Here q=floor((ℓ+1)/2); removing this rounding changes the leading part by O(R^(2−k)), at most O(R^(-1)) for k≥3. The envelope near either z=0 or z=1 has a strict leading deficit, so only a compact interior subinterval can maximize it, uniformly in A. The leading arc function has a strict maximum at z₀=β/(1+β)=1/k and negative second derivative there. Completing a square bounds the gain from perturbing z₀ under the b(1−z) term by O(R^(-1)). The grid step in z is O(R^(1−k)); a nearest grid site attains the same expansion. Thus the maximum arc cost adds exactly b(1−1/k) to leading order. Minimizing over A changes none of this constant term. We obtain
```
b_k = ((k−1)/k) b_(k−1),   b₂=1/4,
```
so b_k=1/(2k).

## Uniform finite budget loss

Induct on k. The lower bound F_k≥D c_k follows directly from the integer recurrence: floor(tℓ/r) can only make the tail harder than its real counterpart, and restricting the opening to integer t cannot improve the real optimum. At k=1 there is equality.

For the upper bound take an optimal real opening x and use t=ceil(Dx) in a balanced diametric bank. For large r we have x≥a_k r^(1/k)>1 by the same compactness argument, so the all-erased full-circle tail disappears. Any surviving arc with a positive residual budget has tℓ/r<D, and hence ℓ<r/x=O_k(r^((k−1)/k)). Its induced half-order q therefore satisfies q^(1/(k−1))=O_k(r^(1/k)). The residual erasure distance differs by **at most one upward** from D(1−xℓ/r)_+: rounding t up can only help the tail, and the floor costs less than one. This costs at most c_(k−1)(q)=O_k(r^(1/k)); the inductive finite loss is also O_k(r^(1/k)). The rounded opening itself costs less than one more. Thus take the same real optimum with the stated uniform error. The finite set of smaller r is absorbed by the fixed-r bounded rounding estimate.

This extends the pure returned-bit erasure result only. It neither models prime gaps nor controls incorrect reports.
