# Exact third-order Rényi dimension of the four-label carry

Extend the [order-two calculation](https://github.com/eliottcassidy2000/math/blob/fa16304e23c3e6a2ba9d6796661bc5df892a7dc1/research/euler-omission-four-label-exact-collision-dimension.md) past pair collisions. The probability that three independent draws share a named dyadic cell has exponent 2D_3, where
```
D_3 = (1/2) log_2(512/R) = 0.6190207922...,
R = 217.0612542507...
```
and R is the unique root greater than 216 of
```
x^7−536x^6+102208x^5−8384000x^4+277970944x^3
 −2714632192x²+27665629184x−242934087680.
```
For comparison the order-two dimension is 0.753756…, and the sharp Hölder exponent (large-order limit here) is log₂(4/3).

Proof and integer certificate. Keep the two integer six-state matrices M_0,M_1 of the [carry law](https://github.com/eliottcassidy2000/math/blob/3940cbcd6e90b31c8f4b84aa1caeb7b468cfef19/research/erdos-omission-four-label-binary-carry-gluing.md). Set v=(1,1,4,4,1,1), w=(3,1,2,2,1,3), T=M_0⊗M_0⊗M_0+M_1⊗M_1⊗M_1. Cubing each word mass and summing gives a_h/(24³·512^h), where a_h=v^⊗3 T^h w^⊗3. To certify the scalar recurrence, use
```
c = [0,242934087680,−27665629184,2714632192,
     −277970944,8384000,−102208,536].
```
With r_j=v^⊗3 T^j, direct integer multiplication gives
```
(r_8−Σ_(j=0)^7 c_j r_j) T^i w^⊗3 = 0,   0≤i<216.
```
Cayley–Hamilton propagates all subsequent zeros. The generating numerator, in increasing order, is
```
[13824,−5640192,766476288,−40793014272,640872873984,
 4946393038848,−8542689951744,−607548893822976].
```
Its denominator is the reciprocal septimic above; the Euclidean algorithm mod 101 gives a nonzero constant gcd. Shifting the septimic by 216 gives a negative constant and all positive remaining coefficients, so there is only one root greater than 216 (between 217 and 218). The series has nonnegative coefficients; its positive radius singularity must therefore be the reciprocal of this largest positive root. Since v and w are strictly positive its coefficient growth is also the matrix spectral radius, with an actual root limit.

The exponent is unchanged for the given nonstationary initial state or by keeping the integer part, by the same fixed-prefix split argument as at order two: a split into at most eight masses changes the sum of cubes by at most a factor 8², and after two raw steps every raw state has positive probability. This is about the reference recoding law only.
