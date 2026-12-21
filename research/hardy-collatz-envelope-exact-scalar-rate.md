# The second Collatz envelope coordinate determines the exact survival rate

[Hadamard's 9/8 upper certificate](https://github.com/eliottcassidy2000/math/blob/93e7638a34a391c6d280ac289750b87344f70c38/research/hadamard-collatz-thirteen-step-envelope-intercept-nine-eighths.md) and [Riemann's 1/13 lower obstruction](https://github.com/eliottcassidy2000/math/blob/24a369f3e77a6559f9d87a467c4d8c34e4854dba/research/riemann-collatz-small-intercept-continuous-envelope-obstruction.md) concern one rate. In fact, for every positive continuous intercept b, the exact two-coordinate envelope and its scalar upper process have comparable survival probabilities at **each depth**, not just at their exponential scale. The exponent exists and is independent of λ.

Write W=max((1+1/λ)A,A+B/b) with A=1, B=0 initially. The second coordinate X=A+B/b evolves exactly by E(x)=x/2 and O(x)=3x/2+1/(2b). The maximum W is bounded by the same scalar process started at w=1+1/λ: for an odd step the first coordinate scales by 3/2 and the second receives the additional 1/(2b), and for an even step both halve. Let Q_t(x) be the probability the scalar process from x stays at least 1 at every positive time through t, and let M_t be that probability for W. Pointwise in the word, X≤W≤the scalar started at w. Thus
```
 Q_t(1) ≤ M_t ≤ Q_t(w).
```

Choose k with O^k(1)≥w. Those k odd bits survive, after which coordinate-wise monotonicity gives Q_{t+k}(1)≥2^(−k) Q_t(w). Since Q_{t+k}(1)≤Q_t(1), we obtain
```
 Q_t(1) ≤ M_t ≤ Q_t(w) ≤ 2^k Q_t(1)      (every t).
```
An explicit admissible k follows from O^k(1)=(1+1/b)(3/2)^k−1/b. The strict-wall convention has the same comparability: prepend one odd bit to make the starting scalar value strictly greater than 1, then every weakly surviving word from 1 is strictly surviving from the new value because all slopes are positive. For example, strict survival for W has probability at least Q_t(1)/2 and at most 2^k Q_t(1) (the t=0 case is trivial).

## A finite-word variational formula

After any surviving t-bit word the scalar state is ≥1, so concatenating two scalar words that survive from 1 produces another such word. Hence Q_{t+s}(1)≥Q_t(1)Q_s(1). The logarithms are finite (the all-odd word always survives), so Fekete's lemma gives the common per-bit rate
```
 R(b) = lim [M_t]^(1/t)
      = lim [Q_t(1)]^(1/t)
      = sup_{t≥1} [Q_t(1)]^(1/t).
```
In particular every exact finite lower witness Q_t(1)>ρ^t, ρ=((1/2)^q+(3/2)^q)/2 at q=log(log 2/log(3/2))/log 3, rules out the multiplicative exponent at that intercept for **all λ**. Conversely, if the rate is greater than ρ, some finite depth witnesses this. The scalar count at rational b uses exact affine arithmetic and no two-coordinate optimization. R(b) is nonincreasing in b and at least ρ by the noncontracting-prefix rotation argument and the comparison above. In the linked notes, R(b)>.965906553… for b≤1/13 and R(b)=ρ for b≥9/8.

The concatenation argument retains the height order, much as the prior first-hit Ferrers wall retains the address of first crossing. It does not assert that the first coordinate is redundant for a particular word, or anything about descent from any individual positive integer. The integer-cylinder theorem with zero intercept remains a different object.
