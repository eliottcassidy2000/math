# The sharp odd-port surcharge for a singleton notch

At one named frequency, write the nonnegative port phases as u₁,…,u_r with fixed sum t. Require E exp(iu_j)=0 for every singleton port. Denote the minimal possible t by t_r. The [even-port threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f0592e8177040372995a438586f06f5e7cfa70/sources/artin-finite-character-port-budget.md) is rπ/2 and forces a balanced binary layer. For odd r that layer is impossible. The parity overhead in continuous phase units is
```
t_r = rπ/2 + π³/(8r) + o(1/r)     (r odd, r→∞).
```
At frequency v, all times are divided by v. This statement concerns singleton notches, not vanishing of pair or higher mixed characters.

## Two offset layers give the upper bound

Write r=2k+1 and t=rπ/2+ε. Let a=(π/2+ε)/k, b=(π/2−ε)/(k+1). Consider two states and then permute ports uniformly within each: L has k phases π+a and k+1 zeros; H has k+1 phases π−b and k zeros. Both have the required total. Their sums of exp(iu) are
```
Z_L = 1+k(1−cos a) − i k sin a,
Z_H = −1+(k+1)(1−cos b) + i(k+1)sin b.
```
For ε on the order of 1/k the imaginary parts have opposite sign. A positive mixture canceling them also cancels the real parts exactly when
```
D(ε) = [1+k(1−cos a)] (k+1)sin b
       + [−1+(k+1)(1−cos b)] k sin a = 0.
```
Uniformly for ε bounded by a constant times 1/k, Taylor expansion gives D(ε)=−2ε+π³/(8k)+O(1/k²). By continuity a zero lies at π³/(16k)+O(1/k²), using a sufficiently large uniform error constant to bracket the sign. The mixture thus realizes the claimed upper bound on a single positive simplex, without an extra phase register.

## The half-integer occupancy forces the coefficient

Use the even-port proof's pointwise nonnegative certificate
```
f(u)=u+sin u−(π/2)(1−cos u).
```
Its only zeros on [0,∞) are 0 and π. It grows at infinity, is linear to first order at zero, and f(π+x)=(π/4)x²+O(|x|³). Because all singleton reads vanish, the expected sum of f is exactly ε. To prove the claimed lower bound it suffices to consider ε=O(1/r), by the upper bound and compactness, or take near minimizers. There is a state with sum f at most ε+r^(−2). Every phase in that state is therefore within O(r^(−1/2)) of one of the two zeros. The total phase on the ports near 0 is O(1/r) by linear growth. On the remaining m ports, write u_j=π+x_j. Then Σ x_j²=O(1/r). By Cauchy–Schwarz, |Σ x_j|=O(1), so t=mπ+O(1) and m=r/2+O(1). But r is odd: the distance from rπ/2 to any multiple mπ is at least π/2. Therefore |Σ x_j|≥π/2−O(1/r). A second Cauchy–Schwarz gives
```
ε+r^(−2) ≥ (π/4−o(1)) Σ x_j²
           ≥ (π/4−o(1)) (π/2−O(1/r))² / (r/2+O(1)).
```
This is π³/(8r)+o(1/r). The key is that only about half the ports are near the *quadratic* well; the near-zero well is linear and cannot cheaply absorb the fractional phase.

## Archive connections

- [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): the two layers have the same unmarked limiting occupancy, but the residual is signed and distinguishes which shore is too small.
- [Positive notch threshold stability](https://github.com/eliottcassidy2000/abstract-structures/blob/969b45ec0f5867b7bbe1d9f4eebbdc60fc8205a7/abstract-concepts/positive-notch-binomial-threshold-stability.md): an endpoint well and an interior well have different perturbation costs. This proof uses those orders directly, not a finite mesh assumption.
- [Reflected slack](https://github.com/eliottcassidy2000/abstract-structures/blob/c740e221b481b402a84f62085d035e72ba6a618f/abstract-concepts/positive-clock-sum-port-and-reflected-slack.md): the phase total is fixed state by state. Equality of expected totals alone would allow binary half-sets mixed across the adjacent cardinalities, and would erase the odd surcharge entirely.

The [three-port threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/33c788e4b3bcdfdd1193fe2792716a1debcbc589/sources/artin-three-port-sharp-two-frequency-notch.md) is exactly one full turn; the present asymptotic does not assert an exact odd-r formula or an arithmetic consequence.
