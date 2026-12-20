# Actual cap-six height four reaches depth 12; the last admissible layer stays unrealized through 10^15

[Littlewood](https://github.com/eliottcassidy2000/math/blob/08889bd48d02f6f9b1fcf71e2854a73e8b3ace61/research/littlewood-gilbreath-cap-six-height-four-prime-census.md) finds maximum depth eight for a height-four cone on consecutive primes above 5 under endpoint cutoff 100 million, with full gaps at most 12. [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/551b138042e63922913aef0e5915dffb9a295fc1/concepts/local-update-global-read/gilbreath-cap-six-height-four-excluded-at-depth-twenty-eight.md) proves an all-height cap of depth 27 by a finite wheel. Two extensions measure the gap between prime realizations and wheel templates.

## Actual prime census through endpoint 10^9

An independent segmented odd Eratosthenes sieve, excluding 2, produced 50,847,533 primes. Among consecutive odd-prime blocks starting above 5 and terminating at or below 10^9, with all gaps at most 12, height-four counts at depths 1–12 are
```
1422600, 191919, 57998, 11347, 1974, 477, 126, 20, 2, 1, 1, 1.
```
There were none deeper, and the 100-million slice exactly reproduces Littlewood's counts. All cones reaching depth at least nine are:
```
depth start     end       half-gaps       backward high path to depth 3
9     107599747 107599813 3212345616      LRRRRR
9     244778099 244778153 6121234323      LLLLLL
10    244778089 244778153 56121234323     RLLLLLL
11    244778081 244778153 456121234323    RRLLLLLL
12    244778071 244778153 5456121234323   RRRLLLLLL
```
For these five witnesses I separately trial-divided every odd integer between their endpoints, reconstructed each half-gap triangle directly, and checked that the discarded sibling is zero at every indicated step. The unique depth-12 witness in range extends the same suffix three steps leftward; it is not a claim about the ultimate prime record.

For replay, segment the odd integers from 3 to the endpoint in blocks of 2^20 odd slots, mark multiples from max(p², smallest odd multiple of p in the segment), and stream primes in increasing order. Use Littlewood's edge recurrence: on a gap greater than 12 clear the edge; otherwise set x to the new half-gap, and for each previous edge entry y in increasing depth replace x by |x−y| and count its new height. Only depths through 27 are needed for starts exceeding 17 by the independent wheel bound. The first few starts can simply retain the full current run.

## Exactly ten depth-27 admissible patterns, none realized through start 10^15

Use the [linked hot-ancestor replay](https://github.com/eliottcassidy2000/abstract-structures/blob/551b138042e63922913aef0e5915dffb9a295fc1/concepts/local-update-global-read/gilbreath-cap-six-height-four-excluded-at-depth-twenty-eight.md), stopping at length 28. All ten survivors are fully prime-tuple admissible: each misses a residue at 19,23,29, and larger primes cannot be exhausted by its 29 sites. They come in five reflection pairs. Normalize each 29-site tuple to start at offset zero and sieve possible starts. The wheel modulus through 41 is 304250263527210. In every compatible class, through start 10^15 some listed site has a prime divisor at most 449. This calculation excludes even nonconsecutive simultaneous primality. The first compatible start among all ten classes of patterns is 52450747, so equality to a small sieve prime is impossible. Starts at or below 17 already fail the gap cap.

```
half-gap word                phases          starts checked
4545432123432165456123454545  40320        132534
6545432123432165456123454545  48384        159010
1654543212343216545612345454  80784        265549
3432123456165432123454543212  138240       454554
3432123456165432123454561212  453600       1490884
5454543216545612343212345454  40320        132517
5454543216545612343212345456  48384        159083
4545432165456123432123454561  80784        265498
2123454543212345616543212343  138240       454140
2121654543212345616543212343  453600       1490778
```
Total 5,004,547 candidate starts; none survive. The arithmetic check uses exact integer CRT: for each new wheel prime p, replace each class a mod M with a+jM for j=0,...,p−1, discarding residues in `{-x mod p : x is a listed offset}`. For primes 43 through 499 check each candidate progression by residues `(a mod p)+j(M mod p)` modulo p, until a listed offset is killed. This is an ordinary finite divisibility certificate, not an assumed prime-gap asymptotic.

Thus at these starts depth 27 is already bounded by three; depth 28 stays the known all-height unconditional cutoff. The admissible templates preserve the conditional all-height sharpness of depth 27. Neither observation addresses heights two and three or the prime-2 wall.
