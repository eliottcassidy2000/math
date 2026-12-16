# The first three return lengths of a ternary Collatz table mark

**PROVED for all h≥2 on both signed rails, with arbitrary intermediate tables.** If a 3^h mark is present at the head, the first three candidate shortcut lengths have respectively 1, 2, and 4 legal words. The resulting ternary depths are exact and independent of the initial depth. For h≥7 all seven types strictly increase the actual height. This threshold cannot be lowered. The result does not force an orbit to use near-shortest returns.

Continue [the shortest-spacing theorem](collatz-exact-shortcut-spacing-three-power-table-marks.md) and [the layer budget](collatz-shared-prime-power-quotient-spacing-budget.md). In magnitude n on rail s=±1 use the signed table variable z=s(4n+s). A shortcut step is z→(z+1)/2 on even n or z→3(z+1)/2 on odd n. For a length-t word w with o odd letters (label 1), write

    2^t z_out = 3^o z_in + B(w).
    W(w) = B(w) + 3·2^t.

Starting with W(empty)=3, appending 1 multiplies W by 3, while appending 0 adds 4·2^t. This carry is positive. If the head is divisible by 3^h then the endpoint is marked iff B(w) is divisible by 3^h.

## Exact list

    Duration  Word                 B/3^h   Exact v_3 of endpoint
    h         1^(h−2) 01           1       h
    h+1       1^(h−1) 00           1       h
    h+1       1^(h−1) 01           3       h+1
    h+2       1^h 00               3       h+1
    h+2       00 1^(h−2) 01        5       h
    h+2       0 1^(h−1) 01         7       h
    h+2       1^h 01               9       h+2

Every word and marked starting residue is realizable on both rails by combining the parity cylinder modulo 2^t with the starting 3^h congruence. The displayed column gives exact depth, since h+o is greater than v_3(B) in each row.

## Why no other words occur

For h≥2, the word must end in 00 or 01. A tail 10 gives B nonzero mod 3. A tail 11 gives B exactly divisible by 3, since its last step adds 3·2^(t−1) to three times a multiple of 3. With a length-k prefix u (k=t−2),

    B(u00)=W(u),   B(u01)=3W(u).

Let A(k) be the list of length-k words with W divisible by 3^(k−1), for k≥1. The residue recurrence gives precisely three such words:

    00 1^(k−2),  0 1^(k−1),  1^k    for k≥2,
    with W/3^(k−1) respectively 5,7,9.

Here is a finite-base/induction proof. Check 2≤k≤9 by generating W starting at 3 and replacing a value at level i by 3W and W+4·2^i. For k≥10 suppose a qualifying word ends in r≥1 zeros. The prefix before those zeros has W divisible by 3 (including the empty prefix), so r must be even: the extra term is 4·2^(k−r)(2^r−1), divisible by 3 iff r is even. If r≥4, the total is at most 3^(k−3)+4·2^k<3^(k−1). For r=2, a prefix consisting entirely of ones gives W strictly between 3^(k−1) and 2·3^(k−1). A prefix with a zero gives W at most 7·3^(k−3)+3·2^k<3^(k−1): among length-(k−2) prefixes with at least one zero the maximum is the word with exactly one zero, placed first. Indeed moving a zero left past a one strictly increases W, and for a fixed length the maximum for r zeros is 3^(k−2−r)(4·2^r−1), decreasing in r. Thus for k≥10 a qualifying word ends in 1, which divides the W criterion back to the previous level. The three words and their values follow. The cases k=0 and k=1 use W=3, or W=7,9 respectively. Applying the list to the two tails proves the table, including the displayed small h cases.

## The fastest returns grow at sufficient depth

For h≥7 the minimum bare multiplier across the seven types is at least 3^(h−1)/2^(h+2), and the number of even letters is at most three. The absolute affine carry in n coordinates is at most (3/2)^o−1, by moving the odd letters to the end for the carry bound. Dividing that bound by the actual slope leaves at most 2^(t−o)≤8. Hence n_out ≥ (3^(h−1)/2^(h+2))·(n_in−8). A marked positive n_in is at least (3^h−1)/4. For h=7 these inequalities already give strict increase; both lower bounds improve with h. At h=6, the legal word 00 1^4 01 has slope 243/256<1, and on both rails its CRT progression contains arbitrarily large starts, so it does give descent. Thus h=7 is the sharp uniform threshold for these near-shortest returns, not a statement about longer returns.

Finite check: all binary words of lengths h,h+1,h+2 were enumerated for h=1,…,15; for h≥2 the list above was reproduced.

## The unhalved clock: a descending tie at depth 13

A marked return in the full graph ends even (an odd last step gives z_out=2 mod 3), so it compresses into a shortcut word. Its full duration is t+o. None of the radius-two alternatives in the table beats the shortest shortcut word's full duration 2h−1. Longer shortcut words can, however, **tie with the opposite height direction**.

At h=13 the unhalved word 1000101000100010000000010 has 25 full steps, six odd moves and 19 halvings. Its affine numerator carry is exactly 3^13 and its slope is 3^6/2^19. On the plus rail it takes the marked 460653723101 to 640519265; on the minus rail it takes the marked 375230693923 to 521742202. In both cases the initial and terminal table labels are divisible by 3^13. This word is faster in height reduction than the expanding shortcut optimum and uses six additional shortcut ticks, but ties in *full* time.

More generally insert r copies of 10 just before the last 010 of that full word. The corresponding shortcut prefix carry W was 3^12; odd shortcuts multiply W by 3. Thus the resulting carry is precisely 3^(13+r) and the full duration remains 2(13+r)−1. The slope is (3^6/2^19)(3/2)^r, below one for r<=16. At those depths sufficiently large marked CRT starts give descent, although we only certify full-time minimality for the finite tested range below.

Finite full-step replay: the minimum is 2h−1 for every 2<=h<=23, and depth 13 is the first full-clock tie in the tested initial range. Use the graph with states (z mod 3^h, last_was_odd), even edges z→(z+1)/2 and odd edges z→3z+2 (the latter allowed only if the bit says the previous edge was not odd). Start at (0,false), target the same state, and require at least one move. A forward layer count for h<=13 gives one minimum word for h=2,…,12 and two at h=13. Bidirectional BFS for h=13,…,23 confirms the minimum lengths. To exclude the trivial zero-length meeting, keep states discovered at positive forward distance, or check positive-depth meetings only. Every full word admitted by the no-consecutive-odd condition is a shortcut parity cylinder after compression, since the last edge is even. CRT then gives the marked integer realizations. Beyond this finite range, whether any word beats 2h−1 remains open here.
