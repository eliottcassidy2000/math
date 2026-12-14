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

## Fixed extension degree n: only the halfway subfield can shift the prefactor

This extends to any fixed degree n≥2 using the [all-degree coset formula](https://github.com/eliottcassidy2000/math/blob/53aeaf1e3e86dd351a49df7badd1a1c0f775fb3a/research/pgl2_frobenius_coset_all_extension_degrees_cycle_read_20261214.md). Set N=Q^n+1, y=(α/(1−α))^(1/n), and let c_l count pure Frobenius cycles of length l|n. The fixed fraction has the following uniform equivalent:
```
(|PGL₂(F_(Q^n))| / |PGL₂(F_Q)|) / sqrt(n)
 × exp(−(1−1/n) N H(α))
 × prod_(l|n,l<n) [(1+y^l)/(1+y^n)^(l/n)]^c_l
 × exp(−1_(2|n) (u−α)^2 / [2 n α(1−α)]) .
```
Use the coset fixed-power formula: for each bounded nonidentity smaller-field norm order b there are only O_n,b(Q^floor(n/2)) points in cycles shorter than nb. The all-size cycle bound N/(nb)+O_n(Q^floor(n/2)) makes the terms of sufficiently large b negligible uniformly in a fixed bulk density interval. For bounded b≥2 use the entropy coefficient bound on cycles of length nb and absorb the sublinear short cycles. So pure Frobenius alone supplies the asymptotic.

Under the y-tilt, the length-n cycles give n·Bin(c_n,α) independently of a short-cycle contribution T. The latter has variance O_n(Q^floor(n/2)), hence fluctuation o(√N). Its residue mod n is asymptotically uniform: the Q+1 singleton bits have probabilities bounded away from 0 and 1, so all their nontrivial modular Fourier coefficients decay geometrically. When n is odd, E T−α·(number of short-cycle sites) is o(√N), because every proper divisor is <n/2. When n is even, the Q^(n/2)+o(√N) sites of length n/2 have selection probability u, and all lower strata are o(√N). Hence the mean displacement is (u−α)√N+o(√N) only in the even-degree case. The long-cycle variance is nNα(1−α)(1+o(1)); applying its local Stirling law with the 1/n residue fraction and dividing by the ordinary binomial mass yields the formula. The proper-cycle factors retain every subfield stratum at its exact exponential scale rather than discarding them in o(N).
