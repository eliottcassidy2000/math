# The shore-rigidity boundary is sharp on actual consecutive primes

The [affine boundary classification](https://github.com/eliottcassidy2000/math/blob/ade61507f05ac29bee0e0ef7330884bc49c3a3f8/research/gilbreath-shore-rigidity-exact-boundary-divisor-staircases.md) gives abstract nonrigid words at four, five and six raw sites. All literal-binary boundary types in that classification already occur on consecutive primes at unit scale. In particular the geometric sharpness at four sites for a nonzero literal target is not merely a synthetic example.

Use p_i=p_0+2(M i+b_i−b_0), with M>2. The leaves of the finite check are as follows:
```
word    M   consecutive prime sites          literal depth-three target
0012    5   15139 15149 15161 15173           1
2210    4   359 367 373 379                   1
0122    5   20509 20521 20533 20543           1
2100    4   971 977 983 991                   1
00112   4   683 691 701 709 719               00
22110   5   691 701 709 719 727               00
01122   4   691 701 709 719 727               00
21100   5   683 691 701 709 719               00
001122  4   683 691 701 709 719 727           000
221100  5   37861 37871 37879 37889 37897 37907  000
```
The six-prime block at 683 is especially informative. In half-offsets it has two exact unit three-shore readings, with slopes 4 and 5 and complementary words 001122 and 221100. Their shared two-shore reading has slope 9/2 and residuals 0,−1/2,0,−1/2,0,−1/2. Thus the alternative two-shore model can have half the original vertical scale while the raw prime sites remain identical. The five-site subblocks inherit both descriptions.

All witnesses were obtained in an increasing sieve of prime windows and are the first occurrences for their respective named word at c=1 and M>2. The replay checks both the ordered windows and the literal outputs. To reproduce, sieve all numbers through 37907, discard prime 2, and for each candidate word b of length n scan the consecutive prime windows in increasing order. From the first gap compute M=(p_1−p_0)/2−(b_1−b_0). Keep only M>2 and check all offsets against the displayed formula. The first matching window is the corresponding row above. Compute its third absolute-difference row on half-offsets to obtain the displayed target. This finite scan tests genuine adjacency rather than testing only the listed sites for primality.

The examples prove sharpness on these actual finite prime tapes only; no infinite realization or Gilbreath wall claim is made.
