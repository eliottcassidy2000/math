# The shortest one-mark 81/64 resonance is 24 digits

In [Euler's all-order marked model](https://github.com/eliottcassidy2000/math/blob/b9b8e23a4b9c5b5058ffd1ffcde828ba87657307/research/principia-all-hasse-marks-exact-resonance.md), the first moment admitting a modular-only collision with one Hasse mark is 177. At that moment the **minimum common word length is 24**, not just some finite length. This is for unrestricted signed words in the [public carry model](https://github.com/PrincipiaMathOrg/collatz/blob/main/RESEARCH_NOTES.md), not a pinned phase, admissible Collatz itineraries, or a solution to Collatz.

## Two boundary envelopes
Write the carry from the zero end as x_0=0, x_L=b and d_i=81 x_i−64 x_(i−1), i=1,...,L. The weighted digit difference equals 81^L b by telescoping. The integer carries are forced by congruence modulo 81^L, peeling digits from the low end and using gcd(64,81)=1. The first mark is 0=Σd_i=17 Σ_(i=1)^L x_i+64b, so 17 divides b. With D=2·177=354, iteration of |x_i| ≤ (64|x_(i−1)|+D)/81 bounds |b|≤20. Sign symmetry leaves b=17 and the required sum of the carries including the terminal carry is −64.

For any L the two lower envelopes are
```text
f[0]=0;  f[i] = ceil((64*f[i-1]-D)/81)
g[L]=b;  g[i] = ceil((81*g[i+1]-D)/64)
```
Every admissible x_i is at least max(f[i],g[i]). For L=23 that pointwise envelope is
```text
0,-4,-7,-9,-11,-13,-14,-15,-16,-17,-17,-17,-13,-6,-1,3,6,9,11,13,14,15,16,17
```
Its sum is −56, impossible. Any shorter witness could be padded on the zero side to length 23, preserving the endpoint, the mark, and the digit cap. At length 24 an explicit list after x_0=0 is
```text
-4,-7,-9,-11,-13,-14,-15,-16,-17,-17,-17,-17,-10,-4,1,4,7,9,11,13,14,15,16,17
```
The sum is −64 and the largest absolute digit is 353. Every integer in [−354,354] is a difference of two sums of 177 signed digits, independently per column.

## Exact single-mark feasibility at every length and budget
For D≥81 the lower and upper boundary trajectories separately satisfy the edge cap (rounding error at most 80). Their pointwise max for the lower pair and min for the upper pair likewise satisfy it, because each edge inequality is monotone in the neighboring carry when written as an upper or lower bound. If the two envelopes cross, there is no witness. Otherwise they match the endpoints and give the least and greatest admissible carry paths, respectively.

The sums between the two extrema have no integer gaps. Compare a path to the maximal path and try to raise any smaller coordinate by one. A blocking neighbor must itself be smaller than maximal (otherwise the maximal path violates that edge). If every smaller coordinate is blocked, the directed blocker graph on a line must have a two-cycle. But one adjacent coordinate can be blocked by the edge only near +D and the other only near −D: the requirements are d≥D−80 and d≤−D+63, incompatible for D≥81. Hence a lift by one is possible until the maximal sum is attained. This gives an O(L) test for the single mark at a specified endpoint. It suffices to use b=17 for the first resonance at any D: the lower envelope is increasing in b, while the target −64b/17 decreases, and for b=17 the maximal path has nonnegative entries whenever that endpoint is reachable. The latter follows by taking the pointwise maximum of any feasible path and the zero path, which keeps endpoints (0,17) and satisfies all edge bounds.

## What is forced with every number of marks
Let a=64/81. For r≥1 let D=2 ceil((17^(r+1)+64)/2), the critical digit budget from Euler's theorem. Because the first mark forces the digit sum to vanish, the largest possible weighted sum over the continuous box has +D on the highest floor(L/2) weights, −D on the lowest floor(L/2), and 0 in the middle if L is odd. This follows by moving mass uphill along the strictly ordered geometric weights, giving
```text
|b| ≤ (D/17) (1−a^floor(L/2))(1−a^ceil(L/2)).
```
Euler's terminal divisibility forces |b|≥17^r, and D−17^(r+1)=65, so a^floor(L/2)≤65/D. In particular the critical length is at least 2 ceil(log(D/65)/log(81/64)). This is a lower bound, not an exact length for higher marks. The two-envelope proof of 24 is stronger at one mark.

Three archive transfers: the [one-column Pascal overlap](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT-RANK-SEVEN.md) tests which dependencies survive an actual overlapping seam: here both carry envelopes must use the same index. The [clone-clock shear countertest](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/05-knowledge/results/clone_clocks_negative_collatz_20261113/BRIDGES.md) motivates keeping the endpoint marked rather than assuming a nominally preserved coefficient is invariant outside its family. The [empty-mark Gram inverse](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/05-knowledge/results/shared_crt_gram_empty_mark_sharp_noisy_inverse_erdos_20261212.md) distinguishes exact recognition from the cost of recognition: here the new observable is horizontal length at fixed sharp vertical budget, not another proof of the vertical threshold.
