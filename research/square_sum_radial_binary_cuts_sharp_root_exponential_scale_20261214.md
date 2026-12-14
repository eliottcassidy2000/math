# The optimal binary radial cut deficit is root-exponential

Let E_n be the infimum of the radial Gram deficit over binary signs on [0,1] with at most n intervals of constant sign. There are absolute positive constants c,C,c₀,C₀ such that
```
c₀ exp(−C√n) ≤ E_n ≤ C₀ exp(−c√n).
```
Thus the stretched-exponential exponent 1/2 in the [dyadic Chebyshev construction](https://github.com/eliottcassidy2000/math/blob/90beb3400048f8f3d94753eeb6b224e31474e1d2/research/square_sum_radial_gram_multiscale_binary_cuts_20261214.md) is optimal in order. The claim concerns macroscopic binary cuts in the radial limit, not arbitrary finite graph cuts.

## A monic polynomial cannot vanish across a whole interval

If P is monic of degree m and I has fixed length ℓ>0, then ∫_I |P| ≥ c exp(−C m), with constants depending only on ℓ. In fact set h=ℓ/(m+1), apply the m-th forward difference at each x in the first h-subinterval, and integrate. The difference is m!h^m, and the shifted intervals are disjoint, giving 2^m∫_I|P|≥m!h^(m+1). This bound includes m=0.

## Recover a marked sign on one sparsely switched scale

For J=ceil(√n), use a_j=8^(−j), j=1,…,J, and the x-regions where z=exp(−x²/a_j²) lies in [1/10,9/10]. These regions are disjoint: their inner and outer radii have ratio less than 8. Some such region, at scale a, has at most m≤n/J switch points in its interior (endpoint jumps do not affect the integrals). Let P(z) be monic with roots exactly at the z-images of those switches. Up to one overall sign, f(x)P(z) is nonnegative throughout this region.

Take B(z)=z(1−z). In the inner subinterval [2/5,3/5] one has B≥6/25; outside the marked region B≤9/100. Also |P|≤1 on [0,1]. Since dx/dz in absolute value is bounded below by c a on the inner subinterval, the signed integral of P(z)B(z)^L within the region is, in absolute value, at least c a exp(−C m)(6/25)^L. Its outside contribution is at most (9/100)^L. Choose an integer L=O(1+m+log(1/a)) so the latter is at most half the former. Therefore
```
|∫₀¹ f(x) P(exp(−x²/a²)) B(exp(−x²/a²))^L dx|
  ≥ exp(−C'(1+m+log(1/a))).
```
Both m and log(1/a) are O(√n). The signed polynomial is a linear combination of exp(−j x²/a²) with j≤m+2L and coefficient ℓ1-norm at most 2^(m+L). At least one of these actual Gaussian measurements therefore has absolute value δ≥exp(−C''√n) at t₀=j/a²≤exp(O(√n)).

Finally I_f(t)=∫₀¹ f(x)exp(−tx²) dx has derivative of modulus at most 1/3 on t≥0. For t in [t₀,t₀+δ] its magnitude stays ≥2δ/3. The Gram measure t^(−1/2)dt gives that interval mass at least δ/√(t₀+δ). The Gram deficit is consequently ≳δ³/√(t₀+δ)≥exp(−C'''√n). All constants are independent of the arrangement of the switches. The upper bound is the dyadic moment construction. This proof makes the missing information explicit: few switches leave at least one scale where a finite polynomial in the Gaussian reads recognizes the sign.
