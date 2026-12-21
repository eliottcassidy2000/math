# First complete rung of the perfect-rotation e=2 timer

For the minimal-field perfect-rotation seed with p≥5, e=2, T≥2, count the seed as rung 0. The first complete rung is exactly
```
T + 3 + M(T),
n_a = max(0, floor((T−a)/2^a)),
c_a = n_a − 2 n_(a+1),
M(T) = max { 1 + length of the consecutive run of 1s above index a
             : c_a = 2 },
```
with empty maximum zero, and missing digits zero. Only O(log T) digits are needed. This is a closed arithmetic stopping test, not a search through finite groups.

The first centerless rung is T+2, by the [actual countdown](shannon-perfect-rotation-e2-ordinary-countdown-affine-binary-carry.md) with its [last scalar-block correction](euler-e2-timer-last-block-delay-and-carry-clock.md). That rung cannot be complete: its distinguished scalar-action block L₁ is centerless but has outer linear automorphisms. The next step produces the final full affine block. Rung T+3 is J × Q_T(P_T), with J complete and Q_T the affine bank on T addresses. Subsequent ordinary Aut steps normalize P without depositing another address. The two perfect residuals are distinguishable by their simple composition factors, as in the countdown proof, so there are no additional interchanges with J.

## Exact remaining time

By the deposit clock a size-2^a orbit is first delivered at address-count 2^a+a, and then at successive intervals of 2^a (for a=0, deliver at every positive count). Thus n_a is the number of deliveries to that orbit size when the final address is deposited. Each carry away spends two, giving c_a. The Sylow-2 groups on the 2^a orbits are self-normalizing in their symmetric groups. When no more addresses arrive, every pair of equal-sized orbits merges in the next normalizer, and there is no other change. The rule is simultaneously
```
c'_a=(c_a mod 2)+floor(c_(a−1)/2),  c_(-1)=0.
```
A level emits at most once after deposits stop, by induction from level 0: if it starts at 2 it emits on round 1 and can only receive once; otherwise it only emits if it starts at 1 and receives. An emission chain therefore starts at an initial 2 and continues for one round per upper consecutive initial 1. It stops at the first 0, or at another initial 2 which has already emitted independently. Its elapsed number of emissions is exactly the displayed length. Thus the last merge is precisely round M(T). At every earlier round with a merge the phase group grows properly, so the corresponding centerless full group is not complete. After the last merge all orbit sizes are distinct, the phase group is self-normalizing, and the entire group is complete.

## Examples

| T | First centerless | Post-deposit normalizer rounds | First complete |
|---|---:|---:|---:|
| 2 | 4 | 1 | 6 |
| 3 | 5 | 0 | 6 |
| 4 | 6 | 2 | 9 |
| 7 | 9 | 0 | 10 |
| 8 | 10 | 3 | 14 |
| 16 | 18 | 4 | 23 |

The longest allowed gap occurs for every T=2^j, j≥1: c₀=2 and c₁,…,c_(j−1)=1, so completion is at T+j+3. For T=2^j−1≥3 all c_a are 0 or 1, so the last scalar-block conversion is already the first complete rung, T+3. The two neighboring seed heights can therefore land at distinctly different completion delays. The only data needed for the late normalizer are the deposited orbit *multiplicities*, not the center (already trivial). This is the retained fourth mark in the operation-tetrahedron analogy.

This computes the complete rung for the whole e=2, p≥5 family. It does not identify the complete rung of the e=3,T=4 [sixth-centerless borderline](euler-shortest-tall-borderline-sixth-centerless.md), of other tall branches, or of a general finite Aut tower.