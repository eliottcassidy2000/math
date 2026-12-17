# One adaptive parity edit on a fair Pascal row: the sharp endpoint constant

The [Granville-model adaptive-edit estimate](https://github.com/eliottcassidy2000/math/blob/89238e7b047e4b920349ef181dc09ef633bf105f/research/gilbreath-granville-pair-weighted-drift-and-adaptive-edit-rate.md) controls arbitrary edits uniformly over endpoints using a union bound. Here is a different, exactly fair benchmark: at **one** dyadic endpoint n=2^k, start with n independent fair raw bits and make at most **one** adaptive raw bit flip before applying the binary Pascal transform. The largest signed one-letter discrepancy after that flip is
```
(sqrt(3) + o_P(1)) sqrt(n log k),
```
with natural logarithm. Thus the maximal discrepancy of the count of either specified letter from n/2 has constant sqrt(3)/2. The order is sqrt(n log log n), not sqrt(n log n). Degree-two address masks attain the constant; degree-one masks do not. This is not an estimate for the Granville model simultaneously over all endpoints, much less a prime-gap result.

## Boolean address calculation

Order the raw bits from the newest backwards by j in [0,2^k), and label Pascal outputs by i in the same range. An edit at j flips exactly those outputs for which j is a submask of i. In subset language let I_J(x)=1 when all bits in J are one. The binary transform is invertible (unit triangular), so without the edit its signs epsilon_x are again independent fair Rademachers, indexed by all k-bit strings. The edited signed count for J is
```
T_J = (1−2p) S + Y_J,
p = 2^(−|J|),  S = sum_x epsilon_x,
Y_J = −2 sum_x (I_J(x)−p) epsilon_x.
```
The no-edit S is O_P(sqrt(n)), negligible at the claimed scale. The empty mask also has Y_J=0.

For |J|=d the sum Y_J is subgaussian with variance parameter 4np(1−p): multiply cosh bounds for its independent summands. There are at most k^d masks of degree d. The maximum of 8d·2^(−d)(1−2^(−d)) over positive integer d is **3**, attained only at d=2 (for d≥3 the sequence decreases). Therefore, for any fixed c>sqrt(3),
```
P(max_J |Y_J| >= c sqrt(n log k))
 <= 2 sum_(d>=1) k^(d − c²/[8p(1−p)]) = o(1).
```
Indeed each exponent is at most −constant·d. This bound charges the address-dependent support, rather than assigning every possible edit the same full-row variance.

## Lower bound from pairs, including their correlations

Take J to be any of the binom(k,2) two-element sets and set sigma²=3n/4. Then var(Y_J)=sigma². For distinct such J,K the normalized correlation is 0 if they are disjoint and 1/3 if they meet in one bit, by the exact subcube intersections. Let z=(2−eta)sqrt(log k) for fixed 0<eta<1, and count pairs whose Y_J exceeds sigma z.

A single exceedance has probability p_z=(1+o(1)) overlinePhi(z). For disjoint J,K the joint probability is (1+o(1)) p_z², uniformly. To justify these Gaussian comparisons, group rows x by their assignments outside the two or four queried positions. Each group gives an independent identically distributed bounded vector (up to normalization the distribution is fixed). The one- and two-dimensional Berry–Esseen bounds for a half-line or quadrant have absolute error O(n^(−1/2)), exponentially smaller than p_z² in k. For the two-dimensional bound one may use [Bentkus's convex-set Berry–Esseen theorem](https://www.sciencedirect.com/science/article/abs/pii/S0378375802000940), in fixed dimension.

There are O(k³) overlapping index pairs. For those, apply the cosh bound to Y_J+Y_K, whose variance parameter is 2sigma²(1+1/3). Their joint upper tail is exp(−3z²/4). Relative to the square of the expected number of exceedances, the total overlap contribution is at most
```
O(k^(−1) z² exp(z²/4)) = o(1).
```
The diagonal is negligible because binom(k,2) p_z tends to infinity; disjoint pairs give the independent second moment to relative o(1). Thus at least one Y_J is above sigma z with probability tending to one. Send eta to zero and use the upper bound. The common component (1−2p)S changes the maximum by at most |S|.

This links the shape of a Pascal address to a precise adaptive-noise cost. To transfer it, a non-fair model would need comparable joint deviation estimates for the centered subcube sums, including the disjoint-address near-independence used by the lower bound. Comparing the mean signed drift alone does not supply that.
