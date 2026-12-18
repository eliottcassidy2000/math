# A 34-reset seam cannot be extended forward, and local preference can reverse

## Exact forward-extension cost

The [standalone six-return seam optimum](https://github.com/eliottcassidy2000/math/blob/2457aa950e0aadd5e11291e6d593cc4c6379310c/research/riemann-gilbreath-two-depth-ten-windows-exact-phase-reset-budget.md) is 34 at depth ten. If passing starts are required at 0,6,12 on the *same* physical tape, the first seam's minimum is **35**. Conversely all six ways of attaining 34 on the last seam are compatible with a passing window before it. So the obstruction is directional, not simply a penalty for sharing more returns. This strengthens the earlier [34.5 mean lower bound](https://github.com/eliottcassidy2000/math/blob/3ca395b417b5944b7947aad4b4aa79aef22541e3/research/riemann-gilbreath-period-six-optimal-phase-reset-budget.md) to **35** on an infinite chain with starts spaced six apart: every seam with a successor has to pay it. The upper bound is still 38.

The forward-extending 35-reset witness is:
```
15,0,12,103,41,105,17,9,17,102,41,90,17,75,15,103,40,72,86,3,12,6
```
Its first reset set (checked by raw residues) is:
```
257,277,283,293,307,313,317,331,337,347,353,359,367,373,379,389,397,401,409,419,431,433,439,443,457,461,499,509,523,541,557,571,587,599,677
```

To replay the exclusion, take the local phase-box banks at 0,6,12. Let the optional common-phase bank at start s be the 16-return bank shifted by 15s bits into the same 22-return tape. For each triple in `[[347,433,677],[347,463,677],[463,541,677],[347,541,677],[541,647,677],[347,677,751]]`, omit that triple and {431,571,599} from the optional common-phase bank, and append the resulting bank only at s=0. All six intersections are empty. Keep the same omission lists but append the common-phase bank at s=6 instead; all six intersections are nonempty. These are exact box intersections using the linked standalone solver. The capacity-forced primes have no box at length 16 and are already omitted.

## One mark makes the local and asymptotic rankings reverse

The [Mertens coefficient](https://github.com/eliottcassidy2000/math/blob/c5cc9602fbeee3c88bc795ef6d604477f7756199/research/gilbreath-periodic-hub-phase-reset-mertens-law.md) is the leading coefficient per physical return of the sum of separate prime-optimal reset rates. The period-six optimum for immediate seams is 38, but minimizing that count and lowering the asymptotic coefficient are not the same move. Compare:
 
| Tape | Immediate seam resets | Long-run coefficient per physical return |
|---|---:|---:|
| 29,39,17,31,77,75 | 38 | 31.38266663473679… |
| 29,39,17,31,77,96 | 39 | 31.36369252105372… |

Both pass every sixth start. The second tape was found by a single-block move **99 → 96** from another named optimum, (29,39,17,31,77,99), with coefficient 31.40999509953386…. That pair alone already reverses both rankings and changes precisely the fourth block digit, of weight 3. Thus even a one-block change can increase immediate seam resets while lowering the leading long-run cost.

For raw verification, the 39-reset set is:
```
257,277,283,293,307,313,317,331,337,347,353,359,367,373,379,389,397,401,409,419,431,439,443,457,461,463,467,499,509,523,541,557,571,587,599,613,617,619,677
```
Using the linked coefficient replay on the three tapes ending 75, 96, 99, the sums of floored 10^14-scaled rational terms (11,520 units checked each) are respectively 36152831963216785444, 36130973784253889448, and 36184314354663014402. Per-term downward error is <10^-14 after rescaling, which cannot reverse any comparison. The local-vs-long-run separation here concerns a witnessed pair, not a global optimization of the Mertens coefficient, and neither is a claim about actual prime runs.
