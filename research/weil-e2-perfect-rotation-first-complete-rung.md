# First complete rung of the e=2 perfect-rotation timer

For the minimal-field rotation group G_(T,2), with p≥5 and T≥2, count G as rung zero. The first complete ordinary automorphism rung is

    T + 3 + longest occurrence of 2 followed by zero or more 1s
            in the low-to-high digit word c(T),

taking the last term to be zero when there is no 2. The digits have this closed formula:

    A_0 = T
    A_i = max(0, floor((T−i)/2^i))   for i≥1
    c_i = A_i − 2A_(i+1).

Read from low to high, so an occurrence is contiguous and stops at a zero or another two. This formula requires O(log T) digit operations and does not evolve the group or its permutation recurrence. The complete group is J × (AGL₂(F_p)^T ⋊ Syl_2(S_T)), with the natural permutation action. This is the e=2 branch only.

## Why this is the first complete group

Use the [actual ordinary-Aut recurrence](https://github.com/eliottcassidy2000/math/blob/d1602d837d126cb9de383c6e2752f1f86b4b9825/research/shannon-perfect-rotation-e2-ordinary-countdown-affine-binary-carry.md) for e=2 and the [last-block correction and deposit clock](https://github.com/eliottcassidy2000/math/blob/de1e3918392c02cdf5fa60f7a0c3f7f38a4c31d3/research/euler-e2-timer-last-block-delay-and-carry-clock.md). Let F=AGL₂(F_p). All rungs before T+2 have center. Rung T+2 has a distinguishable scalar factor L₁=F_p²⋊F_p^×. It is centerless but not complete, since GL₂(F_p) induces automorphisms beyond scalar conjugation; these extend by the identity across the other direct factors and remain outer. Rung T+3 appends the last full F after normalizing the old bank, so it is J×(F^T⋊P_T) in the corrected notation.

The deposit clock says level i≥1 receives a block at arrival counts 2^i j+i, j≥1. Thus A_i counts all receipts by deposit T, while each departure consumes two. This gives c_i in {0,1,2}. After deposits stop the normalizer sends one block upwards from every 2 in parallel; no new singleton is appended. A level can carry at most once: this follows by induction from level zero since it starts with at most two and receives at most one. If its initial digit is 2 it carries at round one, regardless of a later arrival. If it is 1, it carries exactly one round after the preceding level carries (if that ever happens). If it is 0, it cannot carry. Thus the time of the last carry is exactly the stated longest substring length, including the initial 2.

In the affine-bank normalizer description, a repeated orbit size gives an actual outer automorphism swapping the two orbits. Once all sizes are distinct, each binary Sylow action is self-normalizing, so the whole phase group is self-normalizing. The companion J is already complete and separated by its characteristic perfect residual; the established bank formula therefore applies to the whole ordinary group. This proves minimality, not just an upper bound. Distinct terminal orbit sizes are the binary expansion of T, whose product of binary Sylow actions is a Sylow 2-subgroup of S_T by the factorial valuation.

## Examples and sharpness

    T                2   3   4   5   6   7    8    9   10   11
    No-deposit delay 1   0   2   1   1   0    3    2    1    0
    First complete   6   6   9   9  10  10   14   14   14   14

If T=2^k, the word is 2 and then k−1 ones, so the exact first complete rung is 2^k+3+k. If T=2^k−1 ≥ 3, the word has no two: a two at index i≥1 would force a carry at the next deposit h=T+1=2^k into level i+1, whose stipulated h is congruent to i+1 modulo 2^(i+1), impossible for i<k. At i≥k the digit is already zero. The singleton digit is one. Here the first complete rung is T+3. A deposit-by-deposit replay on T=1,…,16384 independently checked the word and its no-deposit delay against the parallel recurrence.

The plateau is a genuine information distinction: finishing the p-primary counter does not finish the group. The first-hit certificate must also retain the ordered chain of equal-size affine blocks. No higher-e or machine-controlled stabilization claim is made here.
