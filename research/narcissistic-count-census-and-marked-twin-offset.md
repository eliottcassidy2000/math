# Narcissistic census and the marked gap of two

## What the supplied numbers count

These are positive base-b Armstrong (narcissistic) fixed points: a k-digit integer equals the sum of the k-th powers of its digits. The index is the **base**, not digit length. I parsed [Dik Winter’s complete table for bases 2–16](https://deimel.org/rec_math/dik2.htm), checked each listed fixed-point identity with exact integers, and recomputed the totals. There is one discrepancy with the supplied row: base 15 has **202 positive** entries, as also indexed by [OEIS A161952](https://oeis.org/A161952). The supplied 203 equals that count plus zero; it should not replace 202 in a table consistently excluding zero. This observation does not establish how the supplied 203 originated.

| Base | Positive total, factored | Multidigit | Change from previous base | Longest digit length | Multidigit +1 pairs |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 0 | – | 1 | 0 |
| 3 | 5 = 5 | 3 | 4 | 3 | 0 |
| 4 | 11 = 11 | 8 | 6 | 4 | 1 |
| 5 | 17 = 17 | 13 | 6 | 14 | 1 |
| 6 | 30 = 2·3·5 | 25 | 13 | 18 | 4 |
| 7 | 59 = 59 | 53 | 29 | 23 | 4 |
| 8 | 62 = 2·31 | 55 | 3 | 29 | 4 |
| 9 | 58 = 2·29 | 50 | -4 | 30 | 10 |
| 10 | 88 = 2·2·2·11 | 79 | 30 | 39 | 8 |
| 11 | 134 = 2·67 | 124 | 46 | 45 | 10 |
| 12 | 87 = 3·29 | 76 | -47 | 51 | 6 |
| 13 | 201 = 3·67 | 189 | 114 | 61 | 12 |
| 14 | 103 = 103 | 90 | -98 | 64 | 4 |
| 15 | 202 = 2·101 | 188 | 99 | 67 | 10 |
| 16 | 293 = 293 | 278 | 91 | 73 | 19 |

There are 1,351 positive fixed points across these base-indexed lists counting a number again in each base where it occurs. The largest downward jump is 201→103 (−98). Base 14 has a longer maximum digit length (64 versus 61 in base 13), despite having almost half as many fixed points. Base 9 has ten +1 pairs despite having fewer total fixed points than base 8, which has four. Factorization highlights 58=2·29 and 87=3·29 from bases 9 and 12, and 134=2·67 and 201=3·67 from bases 11 and 13. They are coincidences in this census, not known recurrence laws. The prime totals are 5, 11, 17, 59, 103 and 293; 11, 59 and 103 have Paley order (prime and 3 mod 4), which does not transfer any tournament property to the census. The two catalog totals 201 and 103 are not numbers of base-13 or base-14 digits.

## An exact carry theorem

For any base b, a pair of twin primes that are both Armstrong numbers in that base must consist of two single digits. In fact, in every **even base** there is no gap-two pair of Armstrong numbers with at least one multidigit member.

Let F_k(n) be the sum of the k-th powers of the base-b digits of n, with k≥2 fixed. A fixed point at n and n+2 requires F_k(n+2)−F_k(n)=2 if the length stays fixed. For b≥3:

1. **No carry.** Only the units change, by 2. The difference of their k-th powers is at least 2^k>2.
2. **At least two carries.** At least one higher digit b−1 becomes zero, and all changed digits below it strictly decrease. The only increasing digit rises from a to a+1, so its change in k-th power is at most (b−1)^k and cannot compensate the loss.
3. **One carry from a final b−1.** The units become 1; even the maximum possible gain in the next digit gives a total change at most 1−(b−2)^k≤0.
4. **One carry from a final b−2.** The units become zero, so the upper endpoint is a multiple of b and exceeds b. It cannot be prime. If b is even the change in F_k is odd: the next digit's k-th power changes parity and the even units contribute an even difference. Thus this case cannot give a gap-two pair at all in even base.

If the length increases, n+2 is b^k or b^k+1 for k≥1. Their digit-power sums are respectively 1 or 2; neither is fixed. Base 2 has just the fixed point 1, since a k-digit base-2 digit sum is at most k and k<2^(k−1) for k≥3 (check length 2 directly). The same no-carry argument for +1 gives a power change of 1 exactly when the last digit is 0; any carry for +1 has a loss of (b−1)^k and cannot yield +1. Thus multidigit +1 pairs are precisely trailing 0→1 flips. This explains the last column. The census itself contains no multidigit gap-two pair in any of the listed bases, which is a finite observation, not a theorem for arbitrary odd bases without a primality requirement.

## What transfers to the Hardy–Littlewood proof attempt

The prior [radix carry and tournament dictionary](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md) enumerates individual fixed points using digit histograms. For the marked gap-two problem, the right object instead is a **pair** together with the carry of the displacement. Counting the single objects, even exactly base by base, does not produce that pair statistic. The [radix relation-carry theorem](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/01-canon/theorems/THM-2231-relation-carry-completion-and-exact-radix-clock.md) makes the same distinction between arbitrary local carry states and legitimate bounded digit words. The [parallel four-prime route](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md) retains the analogous marks (0,2) and (h,h+2).

There is a simple exact wheel countermodel. Fix a wheel Q≥6 divisible by 6 and split the line into blocks [2Qj−1,2Q(j+1)−2]. In each block choose either {2Qj−1,2Qj+1} or {2Qj−1,(2j+1)Q+1}. Every block in either model has **the same** integer count and full residue histogram mod Q, hence also mod every divisor of Q; all chosen points are coprime to Q. Yet the first model has one gap-two pair per block and the second has none, including across boundaries. Block choices can be mixed without making cross-boundary gap-two pairs, so any proportion of marked pairs can be prescribed while preserving every block histogram. This does not give a counterexample on actual primes. It is a small finite diagnostic: a putative proof whose state stores only such marginal data has no mechanism for the needed gap-two correlation. The Armstrong carry theorem comes from an exact digit-power recursion. No corresponding recursion for primality, or estimate of the marked prime correlation, has been proved here.
