# Three Brownian erasure windows: a mixed coefficient changes sign, but packing is monotone

The [Plasma erased-digit theorem](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/erased_digits.tex#L279-L393) gives limiting retained variance V_f times the probability Ψ of Brownian motion avoiding zero on the **reversed active intervals**. In this note the intervals are those actual Brownian test intervals, after overlap is merged; they are not the original bit windows. The [two-window Hermite law](https://github.com/eliottcassidy2000/each-problem/commit/6d4fedff1ff2f9872350fbb073c65205e208c964) has strictly positive interaction coefficients. Three windows no longer have that property.

## Transfer formula

Write s=log t. The Gaussian process X_s=e^(−s/2)W_(e^s) has variance one and covariance e^(−|s−u|/2), hence is stationary Ornstein–Uhlenbeck (the [Brownian Lamperti transform](https://www.gipsa-lab.grenoble-inp.fr/~pierre-olivier.amblard/Papiers/N%26F2003.pdf#page=9)). Its zero set corresponds to Brownian zeros. Denote the free Gaussian transition of endpoint correlation r by T_r, and the transition killed on hitting zero by K_r. On even functions reflection gives
`K_r f(x)=sgn(x)·T_r(sgn(·)f(·))(x).`
Indeed for x>0 the kernel on y>0 is p_r(x,y)−p_r(x,−y), and the x<0 expression follows by reflection. Write h_j=H_j/√(j!) for normalized probabilists' Hermite polynomials.

For three tested windows let r_i be the endpoint correlation of window i, ρ_i that of gap i, and q_i=ρ_i². Let
```
g_i=K_(r_i)1,      a_j=⟨g_1,h_(2j)⟩,      c_j=⟨g_3,h_(2j)⟩,
M_ij(r)=⟨h_(2i),K_r h_(2j)⟩.
```
The Markov property, reversibility and Mehler give
`Ψ=Σ_(i,j≥0) a_i M_ij(r_2)c_j q_1^i q_2^j.`
This series converges absolutely for q_1,q_2<1: K_r is a contraction and the outer coefficient sequences are square summable. Both outer a_1 and c_1 are positive; both a_2 and c_2 are negative, as in the two-window law. These signs also follow from the integration formulas below.

## Exact mixed sign change

For equal-variance joint normals X,Y of correlation r, set σ=√(1−r²), κ=r/σ and s=σ². Direct truncation of the conditional Gaussian integral gives
```
E[sgn(X) H_2(X) | Y=y]
 = r²(y²−1)(2Φ(κy)−1) + 2rσ y φ(κy).
```
Put g(y)=2Φ(κ|y|)−1. Then `H_4 H_2=H_6+8H_4+12H_2`, and Gaussian integration by parts yields
```
E[H_2 g]=(2κ/π)s,
E[H_4 g]=(2κ/π)(2s²−3s),
E[H_6 g]=(2κ/π)(8s³−20s²+15s),
E[H_4(Y)|Y|φ(κY)]=(8s³−12s²+3s)/π.
```
For example the first three expressions are 4κ times the integral of H_(2j−1)(y)φ(y)φ(κy) over y>0; use the odd Gaussian moments. Combining them gives
```
E[sgn(X)sgn(Y)H_2(X)H_4(Y)] = (2rσ/π)(4r²−1),
M_12(r) = r√(1−r²)(4r²−1)/(2π√3).
```
So the q_1 q_2² coefficient a_1 M_12(r_2)c_2, and by symmetry the q_1² q_2 coefficient, is **negative when the middle Brownian window ends at less than four times its start**, zero at ratio 4, and positive for ratio greater than 4. This is a strict obstruction to all-positive three-window gap coefficients, not a reversal of total gap monotonicity.

## All numbers of windows: smaller gaps give larger retention

For a gap of endpoint correlation ρ, condition on its two endpoint values. The past and future survival factors F(|x|),G(|y|) are nonnegative and nondecreasing in absolute state. Inductively, free OU transitions preserve this property because a Gaussian with fixed variance has larger absolute value stochastically as its nonnegative mean increases. Killed transitions preserve it by using common noise for two nonnegative starts: the larger trajectory stays above the smaller one up to killing. Reversibility gives the same argument for the past factor. Both factors are nonconstant when there are positive-length windows on both sides: at their boundary value zero survival tends to zero, and from state tending to infinity the survival probability over a fixed finite horizon tends to one.

Use Stieltjes layers of these nondecreasing functions. For thresholds a,b>0, differentiation of the bivariate Gaussian over the two opposite quadrant types gives
```
d/dρ P(|X|>a, |Y|>b)
 = 2[φ_ρ(a,b)−φ_ρ(a,−b)] > 0  (0<ρ<1).
```
This follows directly by integrating ∂_ρ φ_ρ=∂_x∂_y φ_ρ. Hence shortening any individual log-time gap, with all log window durations and other gaps fixed, strictly increases Ψ. At zero gaps the intervals merge in log time; at infinite gaps the transition tends to the independent projection. In particular, for m≥2 nondegenerate windows of fixed log lengths L_i and finite strictly positive gaps,
```
∏_i [(2/π)arcsin exp(−L_i/2)]
 < Ψ <
 (2/π)arcsin exp(−(Σ_i L_i)/2).
```
The endpoints are the independent-gap limit and the exact contiguous packing. This changes gap lengths in Brownian log time, not physical bit-erasure lengths, and does not imply a result about actual Collatz convergence.

Archive lenses: [factorial-composition variance correction](https://github.com/eliottcassidy2000/each-problem/commit/081a9571eec68a74d9953504c3e5aebacbb6ea19), [exact conductor-fiber energies](https://github.com/eliottcassidy2000/each-problem/commit/f2191e096bdf195e430a4a171d94d82fe8141afd), and [hidden cycles lost under a quotient](https://github.com/eliottcassidy2000/math/commit/f46f2bc678c8df8c78ee258a1c65eb70e86a4e1a). These are analogies: positive marginal spectral information does not determine the mixed response.
