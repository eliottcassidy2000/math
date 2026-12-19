# A complete direction and mod-4 log can miss a Gilbreath first entry

This uses two actual consecutive-prime windows. It concerns a translated seven-gap cone, not the special Gilbreath left wall starting at prime 2.

The prime lists are

    1630169 1630193 1630199 1630243 1630247 1630253 1630261 1630273
    3226319 3226343 3226357 3226393 3226397 3226403 3226411 3226423

Both starts are 29 mod 30, both spans are 104, and both have the same end half-gaps 12 and 6. The half-gap words differ only by moving four units from the third entry to the second:

    12 3 22 2 3 4 6
    12 7 18 2 3 4 6

In the following table A and B are iterates of D(x)_i=|x_(i+1)−x_i|. The final column lists sgn(x_(i+1)−x_i), the same in each row for both windows. Thus the entire direction log, including ties, agrees. The exact signed-linear transitions on that common chamber also show congruence modulo 4 at every cell.

    depth  A                  B                  signs
    0      12 3 22 2 3 4 6    12 7 18 2 3 4 6    -+-+++
    1      9 19 20 1 1 2       5 11 16 1 1 2      ++-0+
    2      10 1 19 0 1         6 5 15 0 1         -+-+
    3      9 18 19 1           1 10 15 1          ++-
    4      9 1 18              9 5 14             -+
    5      8 17                4 9                +
    6      9                   5

A stays strictly above 2 all the way down its left edge. B first enters the ≤2 band at depth 3. Even a complete order log for adjacent parent pairs plus two low bits cannot distinguish those events. At the decisive cell the two heights are even congruent modulo 8 (9 and 1); the local extra bit there is the 8's bit, not the 4's bit.

**One wrong fresh report.** For this two-candidate replay, use the three threshold predicates h≤2 at (depth, zero-based column) (2,1), (3,0), (4,1). The two outputs are (1,0,1) and (0,1,0). They decode by majority after complementing the middle read, with one possible lie and no physical reread. They are exactly the three cells where this threshold differs. Fewer than three fresh binary queries cannot work even with feedback: with two total reads an adversary can answer the first as A would and the second as B would (following that branch), a transcript allowed for both. This optimal budget is for the named two-candidate fiber, not a universal width-seven protocol.

Exact primality and adjacency replay:

    from math import isqrt
    prime = lambda n: n >= 2 and all(n%d for d in range(2,isqrt(n)+1))
    for start in (1630169,3226319):
        print([n for n in range(start,start+105) if prime(n)])

The primes in those two inclusive windows are precisely the displayed lists. This extends the parity–direction observation to two low bits while fixing both outer half-gaps and the span; it does not constrain the actual wall at prime 2.
