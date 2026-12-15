# A prime-admissible 13-gap packet at the sharp mod-five width

The [third-fold Smith forest](https://github.com/eliottcassidy2000/math/blob/5d75c1a6ca27732a0503c4a60ea68414148c56c1/research/gilbreath-third-fold-smith-forest-sharp-prime-width.md) gives width 13 as the first possible mod-five torsion. Here is a sharp-width packet that passes **all** prime wheels, without scaling away the native unit magnitude. Its consecutive-prime realization is conditional on Dickson; the finite scan below did not find an unconditional witness.

    half-gaps: 12,12,11,9,6,10,5,10,6,3,5,6,6
    first:     0,1,2,3,4,5,5,4,3,2,1,0
    second:    1,1,1,1,1,0,1,1,1,1,1
    third:     0,0,0,0,1,1,0,0,0,0

There are exactly two first-fold zero anchors. At fold two the equality rows are saturated. When the five equal magnitudes on each side are contracted at fold three, their closing row is (5,−5), giving exactly one nonunit factor 5. The mixed signs of the raw half-gap increments do not alter the first magnitudes, but they are what makes the prime positions viable.

## Global admissibility and the conditional consecutive-prime lift

The relative labels, from the first prime, are

    0,24,48,70,88,100,120,130,150,162,168,178,190,202.

The permitted first-prime residue sets mod 3,5,7,11,13 are respectively {1}, {4}, {2}, {5,6}, {9,11,12}. All offsets are even, so use an odd start. Every prime above 13 sees at most 14 offsets and cannot be covered. Hence this tuple is admissible. For every unused offset h from 1 to 201, choose a distinct prime q_h>202 and require the start N to be −h mod q_h. No displayed prime offset is then excluded at any q_h. CRT combines these with a permitted first-prime class. The fourteen affine forms in the resulting progression are admissible, so [Dickson's prime-tuple conjecture](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0010437X16007296#page=2) gives infinitely many consecutive-prime packets with these exact half-gaps. No unproved hypothesis is needed for the Smith or wheel calculations.

## Exhaustive sign sieve for the unit paused tent

Vary independently the ten nonzero first-difference signs and the initial half-gap, keeping the displayed first-magnitude tent. For each sign word and modulus p, integrate the signed tent once to obtain the half-gap offsets from the initial half-gap. For each initial residue, integrate twice those half-gaps to obtain the raw label offsets, **including** the initial 0. Count the complement of those offsets as first-prime start classes. Results:

| modulus | sign words with any unit class | (word, initial half-gap, start) triples |
| --- | ---: | ---: |
| 3 | 16 | 16 |
| 5 | 752 | 1520 |
| 7 | 1024 | 5972 |
| 11 | 1024 | 31950 |
| 13 | 1024 | 56094 |

Combining the wheels leaves only 16 of the 1024 sign words. For each, searching the first 15015 positive *minimum half-gap* values covers all CRT possibilities; any further repetition increases the span. The two minimum-span admissible tuples have span 202 and are reflections. This minimum is within the unit paused-tent family, not among every possible sharp-width chamber. In particular modular survival at 3 requires choosing the sign word and initial gap jointly; choosing wheel marginals separately is not enough. Compare the [signed lift](https://github.com/eliottcassidy2000/math/blob/b8f4de4289e530fa35889e68ac7eefcbc1dcb146/research/weil_gilbreath_fold_chamber_saturated_residue_dickson_lift.md) and the [mod-five cubic wheel at prescribed initial residue](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi_gilbreath_width_sharp_torsion_unit_wheel_cubic_counts.md), which asks a different question about counterfeit residue words.

## Finite prime scan

Among fourteen consecutive odd primes ending at most 100,000,000, 4,889 windows have both endpoint first-fold ties. None gives a mod-five rank loss at fold three. At width 13 both ties are necessary and must be at the endpoints: in the width lower bound two or more Hall-deficient rows cost at least 12 second-fold slots, but width 13 has just 11; a single witness row must use at least ten slots, since each of two edges consumes at least five. A ten-slot row forces two adjacent runs of length five whose signs all agree on each run; the closure then makes the two magnitudes equal and they contract. Thus the witness row spans all eleven slots. At eleven slots each divisible coefficient is still exactly ±5; if both positive runs were adjacent, the row would either make their magnitudes equal or include another nonzero coefficient of magnitude one. The latter is impossible in a rank-dropping witness. Hence the third-fold profile is necessarily five equal positive magnitudes, a zero, and five equal positive magnitudes; closure forces the two magnitudes equal. Up to their common scale this is exactly the displayed tent. To reproduce the scan, after the two endpoint checks discard internal first-fold zeros; contract each maximal positive constant second-fold run; for run indices [i,j) the coefficient is (x_j−x_i)/z_i. A drop occurs exactly when the remaining nonzero coefficients all vanish mod 5. This finite negative scan does not preclude much larger actual prime packets.
