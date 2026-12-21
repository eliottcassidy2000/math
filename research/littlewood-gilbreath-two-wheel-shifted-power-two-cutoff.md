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