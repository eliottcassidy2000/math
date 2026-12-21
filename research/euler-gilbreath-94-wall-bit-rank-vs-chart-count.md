# Early wall comparison bits cost 189 named parities at depth 94

The [sparse encoding of the complete 65,536-gap chart](gilbreath-renewing-chart-sparse-dyadic-tensor-encoding.md) uses one bit per marked gate at each precision. If the lower chart is independently supplied and the target is instead the first **94 wall residues** at the next precision, the [marked wall-impulse matrix](gilbreath-arithmetic-tensor-wall-patch-rank-and-divisor-gluing.md) gives a much smaller exact conditional budget.

On the same true half-gap tape from prime 3, the active gate counts in the depth-94 wall cone and corresponding column ranks are:
```
lower H    marks    rank
2          2231      93
4            92      68
8            30      28
```
Thus the three conditional stages require 189 linear queries in total if each necessary lower chart and top bits are already supplied, compared with 2,353 separate named gate queries in the same cone. **This is not a 189-bit encoding of the lower charts or of the renewal certificate.** At the intermediate stages, knowing just the wall residues does not supply the interior lower chart needed at the next precision, and row-94 interior certification is a different target.

To replay: sieve at least 129 odd primes from 3 and build the true half-gap difference rows through r=94. For each modulus H=2,4,8 and each pair (r,i) with r≥1, r+i≤94 and cell residue H/2, create a 94-bit column whose time-t entry is one iff t≥r+i and (t−r)&i=i. Count the columns and row-reduce over F₂. Each column comes from a single named comparison shared by all the wall outputs. Linear queries attaining rank are the parity values on any independent row set; fewer cannot determine the full set of next wall bits under independent formal signs. Actual signs and lower charts remain linked by positive integer differencing.

This is an exact test of how much information is needed to *read* the early wall at a known lower precision. To *certify* the wall from coarser data, the integer bound or reset proof still has to be carried across the same cone.
