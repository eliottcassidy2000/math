# Exact discrete seams in a whole dyadic counting tree

For \(2^n\) successive integer increments, record their total and every dyadic left-minus-right sum. This is the unnormalized integer Haar matrix \(H_n\). At one split, sum and difference forget exactly one joint bit at every modulus \(2^r\); a whole tree has a precise interaction between levels rather than a naive bit count.

## The integral Smith law and an optimal decoder

Group the leaves in pairs (a_i,b_i) and use the integral coordinates \(a_i,s_i=a_i+b_i\). The raw outputs are the bottom differences \(d_i=2a_i-s_i\) and the remaining readings \(H_{n-1}s\). Replace s by \(2a-d\) and add \(H_{n-1}d\) to the upper readings. These are unimodular coordinate changes over the integers, and yield
\[
 H_n\ \sim_{\mathbb Z}\ I_{2^{n-1}}\oplus 2H_{n-1},\qquad H_0=(1).
\]
Thus the Smith exponents j have multiplicity \(2^{n-j-1}\) for \(0\le j<n\), and exponent n has multiplicity 1. Modulo \(2^r\), the whole observation forgets exactly \(2^n-2^{n-\min(n,r)}\) bits: sum the counts of exponents at least 1,2,…,r. There is a decoder attaining that number. The top transformed report gives \(H_{n-1}a\bmod 2^{r-1}\); recursively decode the low residue of a and supply the one missing high bit of each of its entries. Then \(s=2a-d\) and \(b=s-a\) are forced. When r≥n the budget becomes exactly one bit per internal split, but at lower precision some apparent seam bits are coupled.

For actual nonnegative count data the admissible leaves can reduce the general information budget; the Smith theorem concerns arbitrary residue-valued increments. It is sharp even against some elementary wheel restrictions in the following sense. Group a line into fixed wheel periods and allow at most one point per period at a single reduced residue class. Put ones in the first half of a \(2^{r+1}\)-period dyadic block and zeros in the second, or the reverse. The root total is identical, all proper dyadic differences are zero in both, and the two root differences ±2^r coincide mod 2^r. Yet the two middle prefix totals differ by 2^r. Both data sets obey the wheel. They are synthetic, not alternative prime sequences. This is an obstruction to deducing the missing carry solely from modular wheel admissibility.

## A scale-aware sufficient target on the actual primes

Write \(z_j=E(j)-E(j-1)\) for the integer error increments in the main note. For a dyadic block of N leaves ending at size X, let T be the total and let \(\delta_I\) be the left-minus-right increment total at each internal interval I. The prefix total to any boundary equals \((l/N)T\) plus precisely the contributions on the unique chain of intervals cut by that boundary. In an interval I with cut s leaves from its left end, the coefficient of \(\delta_I\) is \(\min(s,|I|-s)/|I|\), at most 1/2. This follows by expanding z in the constant vector and the signed indicators of the two halves. It is a signed identity, not an energy bound that can hide one anomalous interval.

Hence uniform bounds \(|T|\ll\sqrt N\log X\) and \(|\delta_I|\ll\sqrt{|I|}\log X\) on consecutive dyadic shells would imply the sharp RH-scale bound without a log loss from summing levels: only one interval per level contributes and their square roots sum geometrically. The total over completed preceding shells also sums geometrically. This is a strong sufficient route, not claimed necessary from RH or already proved for primes. The seam determines exactly which local signed imbalance would have to be bounded, while the sparse bit criterion in README is equivalent to RH and asks for no unproved local square-root law.
