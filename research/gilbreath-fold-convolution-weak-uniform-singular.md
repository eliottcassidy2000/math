# Repeated fold-difference convolutions approach uniform without ever becoming absolutely continuous

Use the three octadic alphabets A={0,2,3,4,5,7}, B={0,2,5,7}, D={0,7} and any deterministic itinerary. Let ν be the law of X−X' modulo 1 when both inputs have independent uniform digits on the selected alphabets. Form ν_m as the sum modulo 1 of m independent copies. For every finite m, ν_m is purely singular, with total variation distance one from Lebesgue probability. Nonetheless, uniformly in the itinerary,
```
W_1(ν_m, Lebesgue) ≤ (7/2)ρ^m,
lower local dimension of ν_m at every point ≥ 1 − log(1+7ρ^m)/log 8,
ρ=(2+√2)/4.
```
For itineraries using just A and B, replace ρ by (2+√2)/8. Thus even the two interval-filling orders have an exponentially small transportation discrepancy after repeated sampling, but infinite-resolution absolute continuity never appears at any finite m. Both metrics matter.

## Proof

For a single raw digit difference modulo 8, its kth character is the squared modulus of the ordinary uniform-digit character. The maximum over k≠0 is (2+√2)/4 over the three alphabets, attained for D at k=±1; over A and B it is (2+√2)/8, attained for B at k=±3. These are direct evaluations at eighth roots. The sum of m copies powers each of these characters, so Fourier inversion on Z/8Z bounds every probability's deviation from 1/8 by (7/8)ρ^m. The eighths digit observed in the real expansion differs from the corresponding raw residue by a carry determined by all *later* raw digits. This excludes any need to bound the value of the carry itself. Conditional on all later output digits its distribution is a mixture of translations of the same raw residue distribution. Therefore the same probability bound, and total variation at most (7/2)ρ^m from uniform, hold conditionally on any finite future output block.

For n digits, couple in reverse order to independent uniform digits, with every mismatch probability at most (7/2)ρ^m. The expected distance of the truncated numbers is bounded by (7/2)ρ^m Σ_(i=1)^n 7·8^(−i), and the discarded tail has error ≤2·8^(−n). Let n increase. For the local dimension lower bound, the probability of any n-digit interval is at most ((1+7ρ^m)/8)^n by the same reverse conditioning. A ball of radius 8^(−n) meets at most three such cells.

By [Euler's persistent-mode bound](https://github.com/eliottcassidy2000/abstract-structures/commit/dadc5a64de4964bd358fd2db9eb1585c24ccf587), the Fourier coefficients of ν at frequencies 8^j are uniformly at least a>0, itinerary independently. Their mth powers are ≥a^m, so ν_m is not absolutely continuous (and even W_1≥a^m/(2π) by using the test cos(2πx) at j=0). To rule out a mixture, saturate a Lebesgue-null set of positive ν_m measure by the countable base-eight translation group. Membership is then unaffected by changing finitely many of the independent aggregate raw digits, and the tail zero-one law gives full ν_m mass to the null set. This extends the [one-bit entropy comparison](https://github.com/eliottcassidy2000/math/commit/738421ca11b5114fd06ae419eeda6a75bf1e8903) and [nonstationary entropy clock](https://github.com/eliottcassidy2000/math/commit/d34eb615b700daa73b5d2c8e79d34a6c31dd8501) to repeated convolution without any assumption on order frequencies.
