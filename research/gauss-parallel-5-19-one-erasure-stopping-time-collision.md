# One lost order read defeats a parallel timer, even with its stopping time and Sylow 2-order

Use the [parallel triangular order decoder](littlewood-e2-parallel-order-decoder-triangular-cross-talk.md) for the isolated e=2 timers at primes 5 and 19. Let N be terminal order with the fixed companion order removed. If the named 19-read is erased, supplying both the 2-read and the exact first complete rung **does not** repair it.

For every integer s≥9, the two different inputs
```
(T₅,T₁₉) = (256,2^s), (255,2^s+3)
```
have identical v₅(N), identical v₂(N), and the same first complete rung 2^s+s+3. The missing v₁₉(N) differs by nine. Both timers are genuinely isolated in ordinary Aut: 5 does not divide 19−1 and 19 does not divide 5−1. This is a readout collision, not tower coupling.

**Proof.** The 5-read is 3T₅+T₁₉, unchanged by the displacement (−1,+3). The terminal affine block orders have 2-valuations 5 and 4 for p=5 and p=19, respectively. The binary permutation deposits add T−popcount(T) on each prime. Thus the 2-read is
```
6T₅+5T₁₉−popcount(T₅)−popcount(T₁₉).
```
The linear part grows by 9. The popcount part also grows by 9: the first height goes from a single bit to eight; the second gains two low bits. The 2-read therefore agrees exactly.

The [individual completion time](riemann-e2-completion-collision-ruler-plateau.md) is 3+max_(u≤T)(u+v₂(u)). At n=2^s the value n+s is a new record, since m<n implies v₂(m)≤s−1. At n+1,n+2,n+3 the values are at most n+3, so the record persists. The smaller prime's times in the two cases are at most 256+8+3, and do not affect the parallel maximum for s≥9. Finally v₁₉(N)=3T₁₉ gives the stated difference.

In contrast, if the **5**-read is erased, keeping the 19- and 2-reads does recover the input: recover T₁₉ first, and the remaining function 6T₅−popcount(T₅) is strictly increasing (one addition gains at most one bit). Thus erasure robustness depends on which directed end of the triangular read is lost. One alternate repair for the erased 19-read is the 3-read: it equals T₅+4T₁₉, which together with the 5-read has determinant 11. The odd prime 3 is not itself a timer address. This separates the value of a redundant witness from the intuitive idea that the global binary clock should always repair one missing read.


## Sharp growth of the largest invisible displacement

If both heights are at most X, the largest possible difference in the 19-height between two erased-read collisions is
```
(1/3) log₂ X + O(log log X),
```
even when the exact stopping rung is supplied. The corresponding largest difference in the 5-height is one third of this.

Indeed any collision in the 5-read must move by (−j,+3j) after ordering the two inputs. Equality in the 2-read requires 9j to be the sum of the two popcount changes. For the descending 5-height the change is bounded above by 1+floor(log₂ X); for the ascending 19-height it is bounded above by popcount(3j) using binary subadditivity. First bound both by O(log X), giving j=O(log X), then substitute this into popcount(3j) to get 9j≤log₂ X+O(log log X). This upper bound does not use timing.

For the matching lower bound take any j≥1 and put
```
m = 9j + popcount(j−1) + 1 − popcount(3j),
(T₅,T₁₉)=(2^m,2^(m+2)), (2^m−j,2^(m+2)+3j).
```
The identity popcount(2^m−j)=m−popcount(j−1) makes the two popcount changes add to 9j exactly. Both 19-heights stay on the same record plateau: with s=m+2, for 1≤i≤3j one has i+v₂(i)≤3j+floor(log₂(3j))≤s. The 19-clock also dominates the 5-clock, since its starting height is four times larger. Finally m=9j+O(log j), so for each sufficiently large X a choice j≥(log₂ X−O(log log X))/9 fits both coordinates under X. The hidden displacement is therefore unbounded but logarithmic, despite perfectly observed timing.
