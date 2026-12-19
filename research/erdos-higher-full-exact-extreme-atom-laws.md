# Higher fullness reverses the rare-endpoint asymmetry

Extend the [ordinary powerful-part atom laws](https://github.com/eliottcassidy2000/math/blob/5c2059f166de1853ac4072cc5744fa4a462e26cf/research/erdos-powerful-seam-extreme-residue-atom-asymmetry.md), alongside the [higher-full interior law](https://github.com/eliottcassidy2000/math/blob/51dbb497244e221484882881c1f0f6df48ba230e/research/gauss-erdos-higher-full-conversion-large-deviations.md). For fixed r≥3, let C_r compare taking the r-full part after multiplying k consecutive integers versus multiplying their individual r-full parts. For a uniform CRT start,
```
log P(C_r=max C_r) = −(r−2+o(1))k,
log P(C_r=min C_r) = −((r−1)/r+o(1))k.
```
Thus for r≥3 the maximum is *rarer* than the minimum, unlike r=2. This is an atom law for the correction factor only.

## Local proof

Only p<k matter. The contribution is determined modulo p^r: if the pooled valuation reaches r, count the sum of all individual valuations below r, since larger valuations appear in both products. Otherwise count zero. In particular each positive local event probability is at least p^(−r).

For p>√k there is at most one p² hit. Write c for the number of p-multiples and v for the valuation of the exceptional hit, taking v=1 if there is no exception. The local exponent is
```
0               if c+v−1 < r,
c+v−1           if c+v−1 ≥ r and v < r,
c−1             if v ≥ r.
```
The last line applies when c≥1. If c=0 the contribution is zero. The maximum is therefore attained exactly at c=ceil(k/p)≥2 and v=r−1, giving c+r−2. Conditional on c, the chance of that marked hit is c(1−1/p)p^(−(r−2)). The c possible hits are disjoint.

If p≤k/r, the lesser available multiple count c=floor(k/p) is at least r. The minimum occurs precisely at this count and v≥r, of conditional probability c p^(−(r−1)). For p>k/r there is a positive-probability zero state, obtained by choosing the lesser count and no p² hit; it is already the minimum. If k/p is an integer, there is only one count.

## Aggregate proof

Omit p≤k^(3/4) at cost ≤r Σ log p=o(k). On the remaining primes, the local counts are their two floor-or-ceiling values. The probability of choosing the specified count is the corresponding fractional part, its complement, or one in the integer case. For x=p/k in any fixed interval bounded away from zero and away from its finitely many reciprocal-integer jumps, these probabilities are bounded below. The negative log local maximum divided by log k tends to r−2; the corresponding minimum tends to r−1 for x<1/r and zero for x>1/r. All normalized local costs are bounded by r since the events are nonempty modulo p^r. The PNT, excluding narrow neighborhoods of the jumps and letting their lengths and the near-zero cutoff tend to zero, proves the two rate constants.

The full period divides ∏_(p<k)p^r, so the usual relative count per successful residue transfers both exact atom probabilities to every length-H interval for k≤(1/r−ε)log H. This is enough for relative transfer, not a claim of optimal width.

## Replay

Enumerated every start modulo p^r for p in {5,7,11,13}, r in {3,4}, k=p+1,p+4,… below p². All 220 tests agree with the maximum exponent, exact maximum probability, minimum exponent, and exact minimum probability when floor(k/p)≥r. The open Erdős inequalities concern powerful parts themselves, not this finite-period conversion.
