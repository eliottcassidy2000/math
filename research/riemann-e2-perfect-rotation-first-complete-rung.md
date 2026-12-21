# The first complete rung of the ordinary e=2 timer

For the minimal-field perfect-rotation group G_(T,2), p≥5 and T≥2, start the numbering at G itself (rung zero). The first **centerless** rung is T+2. The first **complete** rung is exactly
```
T + 3 + max_{a : c_a(T)=2} (1 + number of consecutive 1s immediately above a),
c_a(T) = [floor((T−a)/2^a)]_+ − 2[floor((T−a−1)/2^(a+1))]_+ .
```
Here digits are read from the least significant end, [x]_+=max(x,0), and the maximum over the empty set is zero.

## Proof

Use [Shannon's live and bank recurrences](https://github.com/eliottcassidy2000/math/blob/d1602d837d126cb9de383c6e2752f1f86b4b9825/research/shannon-perfect-rotation-e2-ordinary-countdown-affine-binary-carry.md) with [Euler's correction to the last arrival](https://github.com/eliottcassidy2000/math/blob/de1e3918392c02cdf5fa60f7a0c3f7f38a4c31d3/research/euler-e2-timer-last-block-delay-and-carry-clock.md). At T+2 the scalar affine block L_1 is centerless but its Aut adds the missing nonscalar linear actions. That step is strict, regardless of the bank's current permutations (whose normalizer only grows). At T+3 all T affine blocks are in the full bank; its phase group is P_T. The factors outside the bank do not affect the remaining normalizer dynamics.

The cumulative arrivals at size 2^a by time T are [floor((T−a)/2^a)]_+ (including a=0, where there are T fresh blocks). Euler's arrival times give exactly that formula. Each arrival one size up spends two from the current size, giving c_a(T). In the closed bank the parallel update sends one carry to the next site from each site holding two. An initial two emits in round one. An arrival at a site initially holding one schedules a carry one round later; at a zero it stops. An initial two also stops any later arrival: after its first carry, the site was cleared, and only one arrival from below is possible. Formally, induct upward: each site emits at most once, since if it starts with two it emits before the one possible incoming is usable, and otherwise it can only emit after receiving that one arrival. So the last active round is exactly the stated longest carry chain.

At every active round the phase normalizer strictly enlarges (it newly exchanges a pair of orbits), so the centerless bank is not yet complete. When no doubles remain, the Sylow 2-actions are individually self-normalizing and their orbit sizes distinct, so the bank and the whole rung are complete. This proves first hit, rather than just a bound.

## Consequences and audit

At T=2^k the counts from low to high are 2 followed by k−1 ones, so the first complete rung is T+3+k. Thus the correction 1+floor(log₂T) after centerlessness is sharp on every power of two. At T=2^k−1 with k≥2 all the populated slots are ones, so the first complete rung is T+3, the minimum delay.

For T=2 through 12 the first complete rungs are 6,6,9,9,10,10,14,14,14,14,17. The formula was checked against direct parallel recurrence for every T through 8,192.

This is the marked first-hit distinction from the [Recamán landing gates](https://github.com/eliottcassidy2000/math/tree/main/05-knowledge/results/recaman_852655_landing_gates_20261201): terminating the live counter and erasing the last genuine symmetry are distinct events. The [operation tetrahedron](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md) separates the mixed scalar/shear read from the deposited bank; the latter has its own exact binary carry. No conclusion about the first *complete* rung for e≥3 is claimed here.
