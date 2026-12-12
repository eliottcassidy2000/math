# A tied heat visit count has an exact finite-cutoff bias

For a prime conductor p with four signed doubling orbits, write ρ=1/p. Use the digit-chain model with states (+,0,−), inherited from the [coupled-win frequency and angle laws](https://github.com/eliottcassidy2000/math/blob/69e7513327ec7c2abae6cc6660b4fe22f5e0daeb/05-knowledge/results/conditional-gaussian-shapes-on-rare-heat-seams.md). It starts at 0 and either holds with probability ρ or refreshes with probabilities (1/4,1/2,1/4). Put u=# plus visits, v=# minus visits, and let W={u=v>0}.

The Gaussian centering L/4 has an explicit downward correction:
```
E[u | W] = L/4 − (1+6ρ+3ρ²)/(8(1−ρ²)) + O_p(1/L).
```
The full finite distribution of the tied count follows from a two-variable generating function. This extends the [unmarked finite return series](https://github.com/eliottcassidy2000/math/blob/ba14940726d03c8316be84757f9ba47de9a0df67/05-knowledge/results/hadamard_coupled_gaussian_wins_generating_function_and_angles_20261212.md).

## Exact marked series

Write G(s,y)=Σ_(L≥0) s^L E[y^(u+v) 1_W]. Mark visits to + and − by yz and y/z, and neutral visits by 1. As in the unmarked renewal calculation an initial neutral run gives 1/(1−ρs), then any number of independently refreshed runs. Put
```
c=ρs, b=(1−ρ)s, A=1−c−b/2, C=cy, B=(1−c)by/4.
α=A(1+C²)+2BC, β=AC+B.
```
Before extracting the constant term in z the series is (1+C²−C(z+z^−1))/(α−β(z+z^−1)). Indeed each refresh run for a state with mark m contributes its refresh probability times sm/(1−ρsm); summing the three gives the denominator above after clearing the run denominators. Subtracting the all-neutral paths gives
```
G(s,y) = C/β + B(1−C²)/(β sqrt(α²−4β²)) − 1/(1−(1+ρ)s/2).
```
The square root is the power-series branch at s=0. Apparent singularities at β=0 may be removed by the original constant-term expression. The coefficient at s^L y^(2j) is the exact probability of a strict win with tied count j.

## The constant term in the conditional expectation

Near y=1, the dominant singularity r=r(y) is the root near 1 of
```
F(s,y)=A(1−C)−2B=1−d(1+y)s+ρys²,   d=(1+ρ)/2.
```
This follows from α−2β=(1−C)F and α+2β=(1+C)(A(1+C)+2B). At y=1 the other factors give no singularities on the unit circle; the root of F is simple and remains isolated in a complex neighborhood of y=1. Expanding about s=r(y) and using the central-binomial coefficient asymptotic gives, uniformly in a small complex disk about y=1,
```
[s^L]G(s,y) = r(y)^(−L) K(y)/sqrt(πL) · (1+O_p(1/L)),
K(y) = (1−C)^2 / sqrt((1−C²)·2A·J),   J=−r F_s(r,y)=1−ρyr².
```
In K, all unmarked quantities are evaluated at s=r(y). At the root 2B=A(1−C), yielding the displayed numerator and denominator. The first neglected singular term has exponent +1/2; nonsingular terms are exponentially smaller. Uniformity in complex y permits differentiation of the O(1/L) term, restricting the disk once by Cauchy's formula.

At y=1 we have r=1 and r′=−1/2 by differentiating F. Along the root, C′=ρ/2, A′=(1+ρ)/4, J′=0. Therefore
```
K′(1)/K(1) = −ρ/(1−ρ) + ρ²/(2(1−ρ²)) − (1+ρ)/(4(1−ρ))
              = −(1+6ρ+3ρ²)/(4(1−ρ²)).
```
The log derivative of the coefficient is E[u+v|W]. On W this equals 2E[u|W], proving the formula. At p=73 exact digit counts give E[u|W]−L/4 ≈ −0.137590 at L=32, −0.136469 at 64 and −0.136071 at 100; the limiting correction is −0.135370. In the no-hold-memory limit ρ=0 it is −1/8. The shift is a conditional count effect, not a change of the asymptotic Gaussian angle law.
