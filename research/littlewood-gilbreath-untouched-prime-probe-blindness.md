# Prime-valued first-cooling probes can miss genuine consecutive-prime local fronts

In the [synthetic prime-wheel aliases](https://github.com/eliottcassidy2000/abstract-structures/blob/5e5a98990a79817f3c12ece8db2e74b1a1307809/abstract-concepts/gilbreath-first-cooling-prime-wheel-adjacent-pair-threshold.md), two positive-tape fronts disagree only on inputs that would propose composite successors. The same type of blindness occurs for **two unedited local windows of actual consecutive primes**. Here the stronger condition is that each distinguishing input proposes a composite at **both** bases, not just one. These bases differ; no claim is made that full prime-2 histories are indistinguishable.

For half-gap h>0, start b=h and for d=1,...,D replace b by |b−a_(d−1)|. Return the first d with a_d≥2 and b≤1, or 'none'. The input is called prime-valued at base p when p+2h is prime. It is a hypothetical integer next label; only the nearest such label is the actual next prime. If h is greater than 1 plus the sum of a, all the folds take the subtraction branch and no cooling occurs. Thus comparison of the functions requires only a bounded exhaustive check.

## Nine-height witness

The two literal prime sequences, including their actual next primes after the semicolon, are:
```
3171731 3171733 3171737 3171739 3171743 3171761 3171787 3171793 3171799 3171811 ; 3171823
3233381 3233387 3233407 3233437 3233441 3233443 3233453 3233491 3233509 3233521 ; 3233533
```
Their right fronts, obtained by successively differencing the half-gaps, are
```
A   6 3 3 7 3 2 1 1 1
B   6 3 7 3 3 2 1 1 1
```
The bases are both 1 mod 30. The old named mod-4 rows, hot masks, histograms, first two heights, maxima and terminal heights are identical. The fronts differ only by swapping 3 and 7. Both actual next half-gaps are 6; both first-cooling replies are 1.

The only separating inputs (check h=1..28; larger ones never cool) and actual compositeness witnesses are:
```
 h   reply A/B  divisor of 3171811+2h  divisor of 3233521+2h
 1      3/5              3                      3
11      3/5              7                    173
12      3/4              5                      5
13      3/4              3                      3
14   none/4             11                     11
15      5/3             19                    199
16      5/3              3                      3
17      5/3              5                      5
```
This is not just the mod-3/mod-5 synthetic obstruction. Those two wheel primes leave h=11,14,15 here, and the larger named factors are what hide the difference at those addresses. In fact the first-cooling functions agree on **the union** of both prime-valued input sets.

## Smaller witness

Bases 120647 and 134177, also congruent mod 30 (residue 17), have fronts (3,6,1,2,1) and (3,2,1,6,1) from the following uninterrupted windows:
```
120587 120607 120619 120623 120641 120647 ; 120661
134093 134129 134153 134161 134171 134177 ; 134191
```
Both actual half-gaps are 7 and both replies are 3. The separating inputs are 1,5,6,8,9,10,11, with respective proper divisors (17,3,7,3,5,67,3) at the first base and (109,3,11,3,5,7,3) at the second. Testing every integer by trial division through each complete interval verifies no prime was omitted, independently of the sliding-front scan.

Contrast with the [shared gap that *does* separate real local fronts](https://github.com/eliottcassidy2000/math/blob/d20049b012f357b700bd0785e584e22bea99e75c/research/littlewood-gilbreath-untouched-window-cooling-alias.md): actual consecutiveness alone guarantees neither outcome. These examples do not resolve which information suffices for the anchored wall.
