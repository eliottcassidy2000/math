# A maximal reset cap computed without the next prime

The [shallow census through two million](https://github.com/eliottcassidy2000/math/blob/82851db017a2a1450682e29dd9b3697f31dc5c8a/research/weil-gilbreath-genuine-shallow-reset-census-two-million.md) used a cap containing all 64 stored half-drivers and the next actual half-gap. It had 98 nonresets. We can instead compute the exact largest cap that gives a given shallow certificate, using only the already known prime prefix. The distinction matters: only 29 of the original endpoints need more than 64 folds for the actual next half-gap itself.

## Exact online calculation

Fix a right edge of half-drivers a_1,...,a_d, all inside the even part of the edge. Let F_d be their forward composition of x→|x−a_i| on the nonnegative integers. The images of the integer intervals [0,C] are intervals, and they are nested as C increases. The image of [0,1] has exactly two adjacent addresses because parity differences are preserved. Define C_d as the largest C for which F_d([0,C])=F_d([0,1]). It is a prefix-only quantity, independent of the actual next prime.

For all x≥S=sum_i a_i, F_d(x)=x−S, since at every intermediate step the forward subtraction branch applies. If u is the upper endpoint of F_d([0,1]), then S+u+1 lies outside the desired set after folding. Binary search from 1 to S+u+1 is therefore exact. A fold of [l,u] at a returns the interval with upper endpoint max(|l−a|,|u−a|), and lower endpoint zero if a is inside, otherwise min(|l−a|,|u−a|).

Once the actual half-gap lies at most C_d, it has the same eventual apex as half-gap 0 or 1 according to its parity. This certifies only the reduction to two probes, not the values of either probe. C_d is maximal for this *particular shallow coalescence certificate*, not a cap on all gaps giving apex 1.

## Census

Use the same 148,867 eligible endpoints from 317 through 1,999,979. Depth below means min(d,n−1) at the few prefixes too short for the nominal d. The prefix-only cap was computed before comparing it with the next half-gap.

| Nominal depth | Actual next half-gap exceeds C_d | Min C_d | Max C_d | Min C_d / actual half-gap |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 735 | 1 | 538 | 1/41 |
| 64 | 29 | 1 | 1,367 | 2/27 |
| 96 | 2 | 26 | 1,890 | 60/66 |
| 128 | 0 | 36 | 2,914 | 73/66 |
| 256 | 0 | 36 | 2,977 | 129/66 |

The two remaining cases at depth 96 are 1,357,201 (actual half-gap 66, cap 60) and 1,388,483 (half-gap 52, cap 49). At 1,357,201 the cap grows from 46 at 64 folds to 73 at 128. Independently, retaining the original retrospective cap max(a_1,...,a_64,next half-gap) but extending the fold depth resolves all 98 former nonresets by depth **111**. The last is 1,357,333, immediately after 1,357,201.

A second prior-only comparison used A=ceil(b²/j) with b=bit length of the current prime. For j=6 this contained every observed actual half-gap; all entire bands reset by depth 184. For j=8 it misses 13 actual half-gaps, despite every band resetting by depth 137. Using just max(a_1,...,a_64) as a gap cap misses 38,652 cases. These are contrasts on a finite sieve. None is an unconditional Cramér-scale bound.

Replay: sieve through 2,000,000; maintain edge slots 0 through 320 in place, taking the incoming prime as the carry, storing it at each slot and carrying its absolute difference with the old entry. For each eligible prefix read half-drivers for i≤min(n−1,d). Apply the endpoint map above. To compute C_d initialize the search with lo=1, hi=S+u+1 and retain a tested midpoint exactly when its interval equals F_d([0,1]). Do not use the next gap until classifying the already computed cap. The dispersion of the maxima and the separately unproved values of the two seed apices are the remaining barriers to a prime-driver proof.
