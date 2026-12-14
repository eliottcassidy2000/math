# Two small wheels veto short mixed-sign drift periods

Let a fixed word of full gap changes ±2 repeat, with length l and signed net change d in the gap per period. The [primorial argument for repeated gaps](https://github.com/eliottcassidy2000/math/blob/c7b05f3e67a5afa4101e1c8aa8d6723cc54ea5b6/research/gilbreath_periodic_cold_drift_primorial_bound_20261214.md) covers d=0. For d≠0 the period phases are quadratic. **If the word is mixed and survives all repetitions on both the 3 and 5 wheels, then 30 divides d.** In particular, no mixed positive-drift word shorter than 17 can repeat without filling one of those wheels. Adding 7 gives a finite exact exclusion of all mixed positive-drift periods through length 26.

Here a wheel survives when some starting prime-label residue keeps all labels nonzero; the starting gap is allowed to vary. The obstruction transfers to actual prime labels beyond 7 with sufficiently many exact repeat blocks.

## Quadratic charts and bad primes

Let S be the displacement through the first period of gaps, and A_i the offset at phase i within it, for 0≤i<l. The offset after n periods at that phase is
```
A_i + n(S+i d) + l d*n(n−1)/2.
```
The n-dependence of the linear term retains the position of the phase. If an odd prime q divides l but not d, the main quadratic coefficient vanishes, while S+i d cannot vanish at every phase; one arithmetic phase alone fills q.

Now suppose q does not divide l d. Write the global label index as k=nl+i. Completing the square with the same quadratic and linear terms in k for all phases, the phase value set is C_i+aQ, where Q includes zero and all squares and a=d/(2l). Explicitly one can write the offset as a(k+t)²+C_i for t=(S−l d/2)/d modulo q. All images have the **same** orientation, unlike the [opposed Pell mountains](https://github.com/eliottcassidy2000/math/blob/39b750fd5e2e44d278c314f209317b31e11bbae0/research/gilbreath_pell_double_mountain_cold_delay_20261214.md). A repeated C_i is harmless here. A Weil character sum after merging equal centers ensures a hole for q>(2^l(l+1))². The standard expansion has worst unnormalized error at most l·2^(l−1)√q, and zero-polynomial-argument corrections cost at most l holes. Thus a fixed drift word has a finite wheel decision: check every odd prime up to that bound and all odd divisors of l d, with the phase polynomials reduced modulo q. For d>0 and a passing choice of first-gap phase at each prime, CRT and an arbitrarily large even positive starting gap give positive gaps forever and a locally admissible infinite offset set. This does not assert an infinite arithmetic set of primes.

## Rigidity at 3 and 5

At 3 with 3 not dividing d, either 3 divides l and the affine obstruction applies, or the positive-size two-element square translates can leave a common hole only if every C_i is equal. All offsets then follow the same quadratic globally mod 3. The literal signed changes ±2 have distinct residues, so the word is constant. Therefore a mixed word must have 3|d.

At 5 with 5 not dividing d, assume also 5 does not divide l (otherwise the affine obstruction applies). The base square set is {0,1,4}. Translates at separation ±2 cover the entire field; a family missing a point thus has at most two centers with separation ±1 in units of a. Up to the choice of the common center, write C_i=C+a e_i with e_i binary and cyclic. The gap change satisfies
```
±2 = a(2 + (e_(i+2) − 2e_(i+1) + e_i)) mod 5.
```
If a=±1 then each cyclic second difference is an integer in {0,1}, and their sum is zero. This forces constant e and a constant sign word. If a=±2 the allowed integer differences are −1 and 2. The binary triples are then 011,110,101, forcing e to repeat 011 cyclically. The signs repeat a length-three mixed word, up to rotation and reversal of all signs. Its drift per primitive three-step word is ±2, already impossible at 3 by the affine obstruction. Thus a mixed word surviving 3 and 5 must have both 3|d and 5|d; full gap changes are even.

## Short exact scan

For positive drift, a mixed word of length ≤26 with 30|d must have net sign sum 15, and length 17,19,21,23,25. Checking one representative per rotation, the first failing primes have counts:

| period length | 3 | 5 | 7 |
|---:|---:|---:|---:|
| 17 | 0 | 0 | 1 |
| 19 | 5 | 1 | 3 |
| 21 | 50 | 5 | 8 |
| 23 | 340 | 23 | 22 |
| 25 | 1988 | 112 | 25 |

For replay, generate the length-l sign words with exactly (l−15)/2 negatives, keep words strictly lexicographically smaller than every nontrivial rotation (one representative per primitive rotation class), and for each q=3,5,7 count phase offsets from the displayed formula for every g mod q and n=0,…,q−1. Every surviving prime requires at least one initial gap residue leaving an offset hole. All these representatives fail. An omitted nonprimitive word has the same infinite sign tape as its primitive subword, whose smaller positive drift is not divisible by 30 here (a repetition multiplier must divide the net sign sum 15). It therefore fails by the analytic mod-3/5 result. For actual labels larger than 7, seven full repeats suffice to expose the failing wheel. This is a periodic-class exclusion, not a bound for nonperiodic cold runs or the prime-2 wall.
