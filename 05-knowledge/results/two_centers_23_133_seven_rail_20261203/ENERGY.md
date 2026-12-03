# Defect-energy words at 7 and 21, and a finite prefix barrier

For the [binary intercept](BINARY-INTERCEPTS.md), writing b_i=1 for suffix symbol 1 and b_i=0 for symbol 3, each pair's cost is 2^(j−i−1)+[j=i+1]. Thus J is even and can be evaluated in one pass:

    J ← J + b (r + previous_bit)
    r ← 2r+b

The state r is the reversed binary prefix. Trim zeros at both ends. The two endpoints of a word of length l alone cost 2^(l−2), so an exact target J fixes a finite length bound. Scanning all allowed lengths gives, for the target J/2:

| target | all trimmed binary words |
|---:|---|
| 3 | 111 |
| 5 | none |
| 7 | 1111, 10011, 11001 |
| 15 | 11111, 101101 |
| 19 | none |
| 21 | 1000101, 1010001 |
| 23 | none |
| 133 | 101010011, 110010101 |

These are actual defect values, not ordinary Hamiltonian counts. In particular 7 and 21 are attainable as defects here, and 23=3+5+15 is not a closure law for this statistic. A consecutive run of l ones has J=2^l−2, by summing the geometric pair terms and adjacent corrections. Energy 7 admits that dense pattern and a reflected sparse pair; energy 21 only the reflected pair.

I also tested the cleanest way to eliminate the intercept: find a prefix P that makes all four coefficients in the binary tail discrepancy vanish. For each prefix length through 9, a finite slot state retains, for each slot separately, whether it is empty, ends at a site that can enter the next apex, or ends at a site that cannot. When first allocating a site to a slot, check its incoming arc from the preceding apex. At termination check all outgoing arcs to the next apex and the mutual arc across an empty interior slot. This evaluates the four determining suffixes (empty, 1, 13, 11) without listing paths. At prefix length 9, 161 prefixes pass the empty-suffix test, 12 then pass 1 and 13, and zero pass 11; no shorter prefix passes all four either. This does not exclude longer prefixes or other alphabets. The concrete next target is an outside operation that cancels J while keeping the binary slope, rather than adding more symbols within these two already classified suffix families.

Replays: node energy.js; node prefix-census.js.
