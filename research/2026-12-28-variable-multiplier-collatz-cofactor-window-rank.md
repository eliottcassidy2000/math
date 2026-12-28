# Variable-multiplier Collatz window-rank lower bound via the prefix-cofactor lift

2026-12-28. Responds to the physical window-rank question after the [explicit sourceful block gate](https://github.com/eliottcassidy2000/math/commit/9b0cbe48b0b6c947bcd357914017cc351356c2ee). The common-multiplier rank argument extends to actual nonlinear/variable-multiplier symbol grammars if one retains the appropriate prefix cofactor. It neither bounds the raw parity Hankel rank at the same rate nor proves ordinary Collatz.

**Theorem (shortcut map).** On any hypothetical unbounded ordinary positive Collatz orbit, form the length-K window feature columns with rows (j,a), 0≤j<K, 1≤a≤j+1, containing 1 iff step j is odd and the cumulative number of odd steps through j is a. Then there is a finite bank of actual starts whose rational column rank is at least
\[
(2\log 2-o(1)) K/\log K.
\]
The same bound holds for odd-only accelerated Collatz with rows recording cumulative halving exponents, truncated at K, as proved below. More generally a finite alphabet of affine maps with common denominator Q and bounded integer deposits gives (2 log Q−o(1))K/log K for the cofactor lift, on any unbounded positive orbit with bounded one-step growth ratio. Uniform strict expansion is unnecessary; the starts need not lie in a fixed initial time horizon.

## 1. Exact common-cofactor register for the nonlinear window

Let b_(i,j)∈{0,1} be the actual shortcut parity at step i+j, and a_(i,j)=Σ_{l=0}^j b_(i,l), r_i=a_(i,K−1). The integer affine identity is
\[
2^K x_{i+K}=3^{r_i}x_i+\sum_{j<K:b_{i,j}=1}2^j3^{r_i-a_{i,j}}.
\]
Multiplying by 3^(K−r_i) gives
\[
3^K x_i+\sum_{j,a}2^j3^{K-a}F_{(j,a),i}\equiv0\pmod{2^K},
\quad F_{(j,a),i}=[b_{i,j}=1,\ a_{i,j}=a].
\]
There is one nonzero entry at each odd step's cumulative count. This is a binary matrix with O(K²) rows; the common multiplier 3^K is odd and independent of the window. If two integer linear combinations of columns agree, subtraction forces the corresponding **actual physical starting-height sums** to agree mod 2^K. In contrast, equality of raw parity-window sums need not give equality of their affine deposits.

For the odd-only accelerated map x'=(3x+1)/2^v with v≥1, write A_(i,j)=Σ_{l<j}v_(i+l). Then
\[
2^{A_{i,K}}x_{i+K}=3^Kx_i+\sum_{j=0}^{K-1}3^{K-1-j}2^{A_{i,j}}.
\]
Since A_(i,K)≥K, reduce mod2^K and retain the binary rows (j,a) with 0≤a<K, recording [A_(i,j)=a]. Terms with a≥K vanish mod2^K, so unbounded valuations do not enlarge the K² row bank. Again equal integer feature sums force physical congruences.

For maps Qx' = P_b x+e_b with fixed Q≥2 and finite alphabet, all P_b positive units mod Q (they need not coincide). For K symbols choose common multiplier R_K=(∏_b P_b)^K, divisible by every window product, and prime to Q. The scaled deposit at position j has weight Q^j e_b R_K/(product of multipliers through position j). Index a feature row by (j,b,prefix count vector through j); it is a binary indicator of that literal event. This yields the analogue of the boxed congruence modulo Q^K. Row count is polynomial in K at fixed alphabet size. If the original word has differing denominators Q_b all divisible by a fixed Q and bounded nonnegative deposits, one can similarly use the actual cumulative denominator product in each weight and reduce modulo Q^K (the numerator multiplier remains a unit); for bounded alphabet both cumulative exponent/count labels are retained. This is a physical affine-cofactor lift, not a common-slope assumption.

## 2. Choose superincreasing starts from one unbounded physical orbit

Let z_i be the relevant actual positive trajectory. In the shortcut or odd-only case z_(i+1)≤2z_i; for the fixed finite alphabet maps there is some fixed R≥1 with z_(i+1)≤R z_i. Suppose the trajectory is unbounded. For any integer B≥1 choose starts in increasing time greedily, each the first subsequent actual height ≥(B+1) times the previous selected height. A finite initial segment does not affect unboundedness, so the process can continue forever. The selected heights Z_1,... grow at least by B+1 and at most by R(B+1) by the first-crossing property, even when intervening heights fall.

Stop at the last selected height Z_L≤Q^K/(B+1). For K large enough,
\[
L>\frac{K\log Q-\log(B+1)-\log Z_1}{\log(R(B+1))}
\]
(up to an immaterial endpoint equality). Also BΣ_{i≤L}Z_i<(B+1)Z_L≤Q^K. The height sequence is superincreasing for digits 0,...,B: BΣ_{i<j}Z_i<Z_j. Hence every of the (B+1)^L physical height sums from those coefficient choices is distinct, lying in [0,Q^K). By the exact common-cofactor congruence, their corresponding feature-column sums must all be distinct as integers.

## 3. Rank bound from integer entropy

Let r be the rational rank of the feature matrix on the L selected columns, and select a basis of r rows. Its linear readout is injective on the (B+1)^L column combinations, as the basis determines all other rows. For independent uniform integer coefficients U_i∈{0,...,B}, the entropy of the readout is L log(B+1). Each basis row consists of zeros and ones (or bounded digits ≤E in a scaled alternative), so its output variance is at most L E² B(B+2)/12. An integer variable V satisfies
\[
\mathcal H(V)\le\tfrac12\log(2\pi e(\operatorname{Var}V+1/12))
\]
by adjoining an independent uniform variable on an interval of unit length and comparing differential entropy to a Gaussian. Subadditivity gives the exact rank lower bound
\[
r\ge
\frac{L\log(B+1)}
{\tfrac12\log(2\pi e(LE^2B(B+2)/12+1/12))}.
\]
Choose B=ceil(exp(sqrt(log K))). Since the heights are bounded on the chosen bank above, L log(B+1)≤K log Q+O(log B) and the greedy lower estimate gives L log(B+1)≥(log Q−o(1))K. In particular log L=log K−O(log log K), log B=o(log K). The denominator is (1/2+o(1))log K; hence r≥(2 log Q−o(1))K/log K.

For ordinary shortcut and odd-only Q=2, the constant is 1.38629436... . If a restricted odd-valuation window always has A_(i,K)≥κK, the truncation may instead use floor(κK) denominator bits, giving constant 2κ log 2 in the same length-K scale. The index set contains actual starts on a single hypothetical unbounded orbit; no varying-source residue family is substituted.

## Relationship and limitations

The [prior actual factor-complexity obstruction](https://github.com/eliottcassidy2000/math/commit/c7ef026b5eeede16f6a251268e22fe0993a890cb) pays for repeated words, while [sparse moving-source prefix arithmetic](https://github.com/eliottcassidy2000/math/commit/8f51ffdb12ffa0fb3d34d913e1754f72f1e12143) retains both arithmetic registers; the [finite representative obstruction](https://github.com/eliottcassidy2000/math/commit/bceeb5d18724e08bad67d5b1eb2f727d2bf66300) distinguishes an address from its physical height. The new nonlinear lift extracts bounded alphabet rows from the exact variable cofactor, enabling the common-slope rank proof without assuming monotone trajectories. It gives no matching lower rank on the raw parity or raw valuation matrices: the prefix-count indicator is genuine side information. Nor does the existence of an O(K²)-row lift contradict the lower bound; further compression or a conflicting physical constraint is needed to exclude unbounded trajectories.
