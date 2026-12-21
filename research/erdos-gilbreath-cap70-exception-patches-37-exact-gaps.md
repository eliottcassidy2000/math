# Cap 70 at depth six with 37 exact gap reads

[Gauss's exception-patch point](gauss-gilbreath-exception-patch-cap-depth-frontier.md) verifies cap 70 at depth six on the million-half-gap panel using 143 exact half-gaps in eleven full patches. Replacing the other exact values by certified bounds cuts this to **37 exact reads plus 127,448 prime-witness jumps** if the indexed top parity tape is available. Without the top parity tape it takes **48 exact reads plus 127,447 jumps**. The full patches took 127,436 jumps. All counts here are for finite observations, not a uniform bound or a binary reset.

## Verification with partial patches

Read a contiguous neighborhood of each of the eleven exceptional gaps. Between these measured neighborhoods, a prime witness chain with all jumps ≤140 certifies every unmeasured half-gap is ≤70. As usual the exact gap and indexing claims inside measured neighborhoods must be verified separately; primality of the chain is not a rank certificate. No unmeasured gap can be another exception. A depth-six cell whose cone contains no measured gap above 70 is automatically at most 70. Every other cone lies in one of the old length-13 patches, where only the indicated entries need exact magnitudes.

Propagate intervals from the partially read top. Without parity, unmeasured inputs use [1,70]. With parity use [1,69] or [2,70] as appropriate and step two. Given parents with lower and upper endpoints (l,u),(m,v), the absolute difference lies between
```
max(δ,l−v,m−u)    and    max(u−m,v−l),
```
where δ is zero without parity and is the known result parity with step two. This bounds all genuine possibilities even though independent parent intervals can include incompatible lifts. Across each 13-slot patch verify all seven depth-six upper bounds. Adding exact reads cannot increase those upper bounds.

Here i is the zero-based half-gap index counted from prime 3, p_i its left prime, a_i its exact value, and each range gives inclusive offsets from i. The prime-witness chain now resumes immediately past each indicated measured range.

```
i       p_i      a_i  with parity  no parity
149687  2010733  74  -3:2  -3:3
325850  4652353  77  -1:4  -1:6
415067  6034247  73  -1:0  -1:2
491235  7230331  74  0:2  -1:2
566212  8421251  76  -1:2  -2:2
685901  10343761  71  0:0  0:0
733586  11113933  77  -1:3  -1:5
786920  11981443  72  0:0  -1:1
887311  13626257  75  -2:2  -2:2
925060  14246971  71  0:0  0:0
983013  15203977  77  -1:1  -1:1
```

## Replay and scope of the minimum

Sieve the first 1,048,576 half-gaps through 16,290,089, locate the gaps >70, and form each 13-slot window. For each window I tested all 4,096 subsets containing its central exception. Measured coordinates are singleton intervals; initialize other coordinates with the corresponding model above. Run six simultaneous interval-difference rows, and keep the smallest number of exact reads that makes all seven upper bounds ≤70. In both models each window has exactly one smallest mask, and every winning mask is contiguous. The eleven windows are disjoint. Thus 37 and 48 are exact minima **for this independent-interval verifier with the exceptional values required exact**, not for all logical ways of certifying cap 70. Finally, on the complementary intervals choose each farthest reachable prime within 140 until the next measured boundary. This yields the jump counts above, counting segment endpoints as in Gauss's comparison. The revised certificate buys many fewer consecutive-gap measurements at the cost of only 11 or 12 more sparse prime jumps.

## Trade exact neighbors for specified higher bits

The only exact consecutive gaps needed are the eleven exceptional central gaps themselves if the verifier is supplied **82 named higher bits** of the neighboring half-gaps in addition to the indexed parity tape. Skip each exceptional gap in the cap-70 witness chain, but now cover all other slots, requiring **127,449 jumps**. A named bit with weight w checks the corresponding bit of a top half-gap (values below are 0 or 1); it is an actual observed bit and is not inferred from the prime cover.

For a neighboring slot, intersect the positive integers of its known parity up to 70 with its reported higher digits, and take that finite set's minimum and maximum as the interval input. Keep each central spike exact. The same six interval folds then close all eleven patches. Here are the named reads, written offset/bit-weight=value:
```
149687: -3/8=1 -2/4=0 -2/8=0 -2/16=0 -2/32=0 -2/64=0 -1/4=0 -1/8=0 -1/16=0 -1/32=0 -1/64=0 1/2=1 1/16=0 1/32=0 1/64=0 2/32=0 2/64=0 3/32=0 3/64=0
325850: -1/16=1 -1/32=0 1/2=1 1/4=0 1/8=0 1/16=0 1/32=0 1/64=0 2/8=0 2/16=0 2/32=0 2/64=0 3/8=0 3/16=0 3/32=0 3/64=0 4/32=0 4/64=0
415067: -1/2=1
491235: 1/8=0 1/16=0 1/32=0 1/64=0 2/8=1
566212: -1/4=1 1/4=0 1/8=0 1/16=0 1/32=0 1/64=0 2/4=1
685901: (none)
733586: -1/2=1 -1/4=1 1/2=1 1/4=0 1/8=0 1/16=0 1/32=0 1/64=0 2/2=0 2/8=0 2/16=0 2/32=0 2/64=0 3/8=0 3/16=0 3/32=0 3/64=0
786920: (none)
887311: -2/8=1 -1/2=1 -1/8=0 -1/16=0 -1/32=0 -1/64=0 1/8=0 1/16=0 1/32=0 1/64=0 2/2=1 2/8=1
925060: (none)
983013: -1/2=1 -1/4=1 1/16=1
```
This is a constructive bank, obtained by deleting higher-digit measurements and rechecking all interval outputs. No minimum is claimed for that bank. It reduces exact gap magnitudes from 37 to 11 in exchange for 82 actual bits and one extra witness jump relative to the preceding parity-based bank. The caps and parity tape are unchanged; this does not claim those bits are free to obtain from the raw primes.
