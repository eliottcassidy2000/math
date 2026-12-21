# The exact two-wheel cooling cutoff is a shifted power-of-two test

Extend [Euclid's midpoint and Fermat-wheel law](https://github.com/eliottcassidy2000/math/blob/8a5570a24b3ab4f8e37302f7cb2cf0176dd4a5cf/research/euclid-gilbreath-midpoint-barrier-fermat-wheel-cutoff.md) from the mod-3 first wheel to any odd prime first wheel. For distinct odd primes q,r with r≥5, choose positive even gaps A<C<B in arithmetic progression, all three even, with
     
    B≡0 (mod q),  A≠0 (mod q),
    B≡−A≠0 (mod r).
     
A word is admissible if its prefix sums omit at least one residue at each of q and r. Normalize by mapping the three gaps to 0,1,2; at positive depth the final normalized absolute difference is the actual full-gap difference divided by C−A.

Let b=q−2 and n=r+2q−7=r+2b−3. The **exact first depth whose apex is always binary** in this two-wheel model is

    n     if n is a power of two,
    n+1   otherwise.

For q=3 this is the prior Fermat-prime cutoff. For q=5 the exceptional line is instead r+3=2^k: the cutoff is 16 at r=13 and 32 at r=29. Thus the type of power-of-two coincidence depends on how many short steps the first prime wheel can support, rather than an intrinsic distinction between primes independent of the model.

## Translate the peak into marked steps

By the midpoint barrier, an apex equal to 2 must have no C in its ancestry. In an A/B word the mod-q prefixes visit exactly the initial segment of consecutive multiples of A indexed by the number of A steps. Thus at most b short gaps A can occur. Modulo r the word is a walk with B=+1, A=−1. Its visited integers fill the whole interval from minimum to maximum, so admissibility means range at most r−2.

At length L=n+2=r+2b−1, even spending all b short steps makes the net displacement at least r−1, so no A/B word survives. At length L=n+1, admissibility requires exactly b short steps and range exactly the net displacement r−2. The walk cannot start or end with a down-step. A useful sufficient placement is any b nonadjacent down-steps away from the endpoints: every prefix has at least as many up-steps as down-steps, and every suffix does too. Hence the walk stays between its starting and ending heights, and passes both wheels. These facts govern only finite input cones.

## The last visible Lucas row

At positive depth the all-B extreme tape has zero Lucas XOR; only the short-step indicators contribute. If n is a power of two, the only contributing positions at depth n are the endpoints, and neither can be short. At depth n−1 every position contributes. Place b nonadjacent short steps away from the endpoints; this fits because the interior has length n−2≥2b when r≥5. The associated walk is admissible, and b is odd, giving a hot apex.

If n is not a power of two, it is even and has a nonendpoint Lucas position i, necessarily even. Choose i and i+1 as two alternative places for one short step. The first position contributes, the second does not. Place the other b−1 short steps identically, pairwise nonadjacent and outside {i−1,i,i+1,i+2} and the endpoints. There are at least n−5 positions remaining in at most two path intervals; a largest independent set there has size at least ceil((n−5)/2)≥b−1. Both placements therefore pass the wheels. Their apex parities differ, so one is hot at depth n. This completes the sharpness proof.

Independent replay for 22 ordered pairs with q∈{3,5,7}, r∈{5,7,11,13,17,19,29,31} and q≠r enumerated A/B walk prefixes at the claimed depth and one before, cutting when the count of short steps exceeds q−2 or the range reaches r−1. The recurrence tests the Lucas bit of each short position. The proof itself is unrestricted in q and r.

Example: (A,C,B)=(4,52,100) passes the q=5,r=13 setup. Every actual interior prime-gap run of this alphabet above 13 is binary after normalization at depth 16, if that depth exists in the run. The wheel witnesses show optimality for wheel-admissible tapes, not that a sharp witness at depth 15 actually occurs among consecutive primes. Nothing here certifies the leading prime-2 wall or classifies primes of the form 2^k−3.
## The first r=13, q=5 alphabet not killed by any prime wheel

The {4,52,100} example illustrates the two-wheel formula but is vacuous for long actual prime strings: all its gaps are 1 mod 3. At depth 15 a hot tape has length 16, contains no midpoint, and must have exactly three short gaps (odd parity and at most three under q=5; one would fail the r=13 range bound). If B were nonzero modulo 3, no two consecutive B's could occur, impossible with 13 long and three short gaps. Once B is zero modulo 3, A must be zero too, since the three A's otherwise cover all classes. Thus A and B must be divisible by six and B is divisible by 30. Enumerating B≤150, A<B, and the parity and congruence conditions above leaves only (66,78,90), (36,78,120), and (6,78,150).

Among the 560 placements of three short gaps at length 16, the first two alphabets have no admissible word through all primes ≤17. The third has exactly 14. For example put the 6's at zero-based positions 0,4,10, and use 150 elsewhere. Its prefix offsets are
     
    0,6,156,306,456,462,612,762,912,1062,1212,1218,1368,1518,1668,1818,1968.
     
For primes 2,3,5,7,11,13,17, omitted residues can be taken as 1,1,4,4,1,12,1, respectively. Larger primes automatically miss a residue because there are 17 offsets. The normalized depth-15 apex is 2 by the all-ones Lucas row. Thus **150 is the smallest possible long gap surviving every unanchored prime wheel** for this sharp witness, and this example is not vacuous. It agrees with [the general short-step extension](https://github.com/eliottcassidy2000/math/blob/f9fbd9f019a471e09c89a8ddabad634b1885cc51/research/nemenyi-gilbreath-two-wheel-multiple-exception-cutoff.md), which additionally allows an even short-gap cap.

If Dickson's prime-tuples conjecture is assumed, the same example is realizable infinitely often by consecutive primes. For each integer offset between 0 and 1968 not in the set, choose its own distinct prime larger than 1968 and force only that offset to be divisible by that prime, using CRT. All 17 required offsets then give an admissible tuple of linear forms on the resulting progression: the fresh CRT primes miss all required forms, and at every other prime the slope is invertible and ordinary offset admissibility applies. Dickson makes the required forms prime; the fresh guards make every intervening integer composite once the shift is large. This is conditional sharpness for actual adjacency, not an observed prime run.
