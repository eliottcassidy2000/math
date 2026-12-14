# Quadratic Frobenius fixed classes at every bulk subset density

Put N=Q²+1 and f=Q+1, and consider projective classes of s-subsets of P¹(F_(Q²)). Let α=s/N stay in a fixed closed subinterval of (0,1), let H be natural-log binary entropy, and set u=√α/(√α+√(1−α)). The fraction of those classes fixed by quadratic Frobenius is asymptotic, uniformly in α, to
```
[Q(Q²+1)/sqrt(2)] · exp(−(u−α)^2/[4α(1−α)])
  · exp(−N H(α)/2) · (sqrt(α)+sqrt(1−α))^f .
```
This works for odd and even Q. At the middle it reduces to the [even-field middle-layer factor](https://github.com/eliottcassidy2000/abstract-structures/blob/7980acf5cab67dabe70968a8ed6dec8b620a9d4b/cards/marked-ray-escape/frobenius-orbit-asymptotics.md). Off middle there is a finite Gaussian displacement correction; parity mixing alone does not give the right constant.

## Why no other coset class contributes at this scale

In the [all-characteristic coset classification](https://github.com/eliottcassidy2000/math/blob/a8b1070b8396f9561b9e7f66b929754e62b9825f/research/ramanujan_quadratic_frobenius_coset_cycle_index_even_fields.md), the pure semilinear involutions have fraction 1/[Q(Q²−1)] and polynomial (1+z)^f(1+z²)^((N−f)/2). Every other element has all but at most two points on cycles of length at least three. For z>0 and ell≥d, (1+z^ell)^(1/ell)≤(1+z^d)^(1/d) by the two-coordinate norm inequality. With z=(α/(1−α))^(1/d), the fixed-s-subset coefficient for cycles all of length at least d outside O(1) points is O(exp(N H(α)/d)), uniformly in the bulk. Use d=3 for the other coset types. In ordinary PGL₂ averaging, only the identity contributes at leading order: nonidentity projectivities have at most two fixed points, and use d=2. The polynomial group orders do not alter exponential dominance.

Thus the desired fraction is asymptotic to Q(Q²+1) times the ratio of the involution polynomial coefficient to binom(N,s).

## Tilted local coefficient with two interlaced parities

Evaluate at y=√(α/(1−α)). The involution coefficient equals its value at y times y^(−s) times Pr(A+2B=s), where A and B are independent binomials with parameters (f,u) and ((N−f)/2,α). The tilted value times y^(−s) is
```
exp(N H(α)/2) · (sqrt(α)+sqrt(1−α))^f.
```
Uniformly except for probability o(1), A=fu+o(√N), by Chebyshev (for example allow a deviation Q^(2/3)). Its parity agrees with s with probability 1/2+o(1), since the parity imbalance is (1−2u)^f. Conditional on such an A, the needed B value differs from its mean by (f/2)(α−u)+o(√N). Divide by its standard deviation √(Nα(1−α)/2)(1+o(1)): the standardized offset tends to (α−u)/√(2α(1−α)). The binomial local Stirling estimate therefore gives the Gaussian factor shown in the theorem, with an additional 1/2 for the parity. The discarded o(1) probability contributes o(1/√N), because the maximum binomial point mass of B is O(1/√N) uniformly. Dividing by the central local mass of Bin(N,α) gives exactly 1/√2 times the displacement factor. This supplies the stated uniform coefficient ratio.

This is a finite projective-orbit result in a growing field, not a new exception to the five-phase marked-ray classification or a claim about unmarked arithmetic Frobenius.
