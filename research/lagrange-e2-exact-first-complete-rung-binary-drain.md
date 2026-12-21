# Exact first complete rung of the ordinary e=2 rotating timer

For the minimal-field rotating seed G=G_(T,2), p≥5, T≥2, write G_i=Aut^i(G), starting at G_0=G. The first centerless rung is T+2. The first **complete** rung is exactly

```
T+3 + max( {0} ∪ {j − (T mod 2^j) : 1≤j≤floor(log₂ T)} ).
```

Equivalently it is 3 plus the maximum of T and j+2^j floor(T/2^j) over that same range. It is never the first centerless rung. This classifies the e=2 branch; it does not assign a complete rung to the e=3 shortest tall example or to the other branches.

## Derivation

Use [Shannon's full ordinary-Aut recurrence](https://github.com/eliottcassidy2000/math/blob/d1602d837d126cb9de383c6e2752f1f86b4b9825/research/shannon-perfect-rotation-e2-ordinary-countdown-affine-binary-carry.md) with [Euler's terminal correction](https://github.com/eliottcassidy2000/math/blob/de1e3918392c02cdf5fa60f7a0c3f7f38a4c31d3/research/euler-e2-timer-last-block-delay-and-carry-clock.md). At rung T+2 the bank has T−1 full affine blocks plus the distinct scalar block L_1. At rung T+3 the existing bank normalizes once and the final new full affine block arrives. Thereafter the bank only normalizes. Before T+2 a nonzero center prevents completeness, and at T+2 turning the distinct scalar block into a full affine block is a proper enlargement, so that rung is not complete either.

Index a tick by h=rung−3. Deposit one singleton at each tick 1,…,T; at every tick simultaneously merge each pair of equal-size blocks that was present before the tick, then include incoming blocks. At level j there can never be more than two blocks of the same size: at most one arrives from the preceding level, and a previous pair is removed simultaneously. The within-orbit actions are the self-normalizing binary Sylow actions from Shannon's recurrence.

Let M_j(h) count mergers creating a size-2^j block by tick h, and M_0(h)=min(h,T) for h≥0 (zero for h<0). Paired arrivals at each level merge on the tick after their second arrival: the input has at most one arrival per tick, and after a pending pair merges its possible simultaneous replacement is only a singleton. Thus, including all ticks after the last deposit,
```
M_j(h) = floor(M_(j−1)(h−1)/2)
       = floor(min(T,max(0,h−j))/2^j).
```
If 2^j≤T, its final merger is therefore at tick j+2^j floor(T/2^j). If 2^j>T there is no merger at that level. The first fixed permutation group occurs after the last deposit and all of those final mergers: a pending pair gives a proper normalizer enlargement, and distinct orbit sizes give a self-normalizing group. There is no extra verification rung. Since the companion J is complete and intrinsically distinguished from the affine bank, the first centerless, self-normalizing bank is exactly the first complete whole group.

This gives a sharp total additional delay after centerlessness of 1 through 1+floor(log₂ T), with the upper bound attained when T is a power of two. For T=2,3,4,5,6,7,8,9 the first complete rungs are 6,6,9,9,10,10,14,14. The closed form agrees with direct simultaneous digit recurrence for every T from 2 through 1024 (the proof above does not depend on that test).

## Relation to the operation tetrahedron

The [old g-completion](https://github.com/eliottcassidy2000/math/blob/04c5cd934c8ca8ad7bcfe27aadf7c09a2f69d6b0/05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md) retains actual mixed data, rather than projecting to a coarse remainder. Here the disappearing p-center and the binary carry bank are separate registers. The last live digit produces a block of a different type for one full step, and the fourth read must retain whether an equal-size pair has arrived but not yet merged. Counting only the old center, or only the number of deposited blocks, would not certify this stopping time.
