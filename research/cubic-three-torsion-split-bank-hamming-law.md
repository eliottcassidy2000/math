# A split-prime bank gives an exact averaged Hamming law

This is a deduction from the fixed-family local counts and local-density statements of [Bhargava's cubic 3-torsion paper](https://hexagonmath.org/pdf/2612.03646v1), not a uniform theorem in a growing prime modulus. It gives a way to compare marked classes in the quadratic-resolvent group B(C); it makes no assertion about computing class groups or about other classes.

Fix conductor f, signature, and local types at the totally ramified and other prescribed primes, with a positive-density family as in Theorem 6. Write c0 for the limiting average of |B(C)|−1 in that family. Choose K distinct auxiliary primes p_i≡1 mod 3 outside the prescribed places and not dividing 6f. Make a coordinate active only when the cubic algebra is completely split at p_i. In that case the quadratic algebra is split and its norm-one unramified cube classes give one F_3 coordinate. At inactive places record zero. Let w(b) be the number of nonzero active coordinates for a global class b. Then for every fixed K the limiting mean generating function of the nonidentity classes is exactly
```
Avg_C sum_(b in B(C), b≠1) z^w(b)
 = c0 product_(i=1)^K (1−theta_i+theta_i z),
theta_i = p_i/[9(p_i+1)].
```
In particular the proportion of fields having any nonidentity class with at most s nonzero reads is at most, in upper limit,
```
(c0/2) Pr[sum_i Bernoulli(theta_i) <= s],
```
with independent Bernoulli variables in the expression. A nonidentity class in the full kernel is included. Simultaneous reversal does not affect this statistic.

## Proof: separate the activity mask from the marked value

Condition first on the entire vector of auxiliary local cubic types. Since none of the auxiliary primes divides f, the no-total-ramification local mass is 1+1/p. The completely split algebra has unramified mass 1/6. The local mass product in §6 thus makes the activity indicators independent in the fixed-prime limiting family, with probability rho_i=p_i/[6(p_i+1)]. In the split case at p_i≡1 mod 3 the local unit quotient has order three: the two split unit classes are inverse and one residue coordinate determines both.

Apply Theorem 6 after fixing those local types. At each active prime impose either the zero subgroup or the entire order-three group. Including an unrestricted auxiliary place leaves c0 untouched, since L_p=U_p there; forcing zero multiplies the nonidentity mean by 1/3. Expanding products of the complements gives the complete zero/nonzero indicator first moment. Thus conditional on the activity mask the mean generating function is c0 times a product of factors (1+2z)/3 over its active coordinates. Averaging the mask gives theta_i=2rho_i/3 and the claimed product. No oriented cylinder extension is needed for this Hamming calculation; [Euler's fixed oriented extension](https://github.com/eliottcassidy2000/math/blob/b7268c8a35bc72f214d11636aff3206223f938f5/research/cubic-three-torsion-oriented-cylinder-global-reversal.md) would additionally allow marking arbitrary signed linear combinations at the active places.

If a bad element exists, its inverse is a distinct bad element: B(C) has exponent three, and they have the same weight. The expectation bound divided by two gives the proportion bound. This pairing remains valid for nonidentity elements localized to the zero vector.

## What can be read with missing or corrupted coordinates

For a field outside that exceptional set, the local map is injective and its image has minimum Hamming distance greater than s: a difference of two distinct classes is a nonidentity class. Consequently any pattern of e substituted coordinates and r flagged erasures with 2e+r<=s still identifies the original class uniquely inside this finite family of marked classes. This is a uniqueness statement, not an arithmetic decoding procedure.

For fixed ε>0, if the auxiliary primes are sufficiently large and s<= (1/9−ε)K, the upper limiting exceptional fraction is O(c0 exp(−c_ε K)) by the Bernoulli lower-tail bound. The order of limits matters: first take the discriminant limit for the fixed bank and fixed family, then enlarge the bank. There is no claim of a simultaneous uniform bound when K grows with the discriminant.
