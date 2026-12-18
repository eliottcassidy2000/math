# One lacunary pole gives both first-hit and Bayes amplitudes

Use [the explicit first-hit series](gilbreath-prefix-first-hit-lacunary-series.md), and [the simple dominant positive resolvent pole](gilbreath-switching-prefix-bayes-exact-exponential-rate.md). Let Λ denote the reciprocal of that pole, ρ=1/Λ, D(z)=Ψ_z(1), and C(z)=Ψ_z(z). Then
```
ρ = 0.6746972638734685…
D(ρ)=0,
B = −C(ρ)/D′(ρ) = 0.05864623097…
```
The number of words whose first hit from state 1 occurs at length m is
```
B Λ^m + O((Λ′)^m),     Λ′<Λ.
```
In particular the fair-bit live fraction at length m is
```
0.2956494925170… + D_live (Λ/2)^m + O((Λ′/2)^m),
D_live = B Λ/(2−Λ) = 0.16785102890…
```
The live fraction and the remaining Bayes advantage decay at different rates after removing the nonzero live-fraction limit.

## Why the constants follow

With T the killed two-edge operator, a word first hits at step m iff it stays live for m−1 steps and reaches state 1 then takes the subtraction edge. Thus F_1(z)=z·[(I−zT)^(-1)δ_1](1). The simple-pole proof applies with terminal δ_1: its forcing and evaluation see the positive left and right Perron vectors, and the lengths 2 and 5 exclude any other dominant phase. On the other hand the explicit formula gives F_1(z)=z C(z)/D(z), and both lacunary series converge in a neighborhood of ρ. Here D′(ρ) is nonzero: the first five terms and termwise differentiation at 0.6746972638734684<ρ<0.6746972638734686 already put it between −3.124 and −3.122. For example each term after the fifth is smaller in absolute value than the preceding one by |z|^(64)/(1−|z|^63) or less for |z|≤0.675, and its differentiated bound adds only a factor O(2^k). Multiplication by 1−z/ρ thus gives limiting amplitude −C(ρ)/D′(ρ). Summing the coefficient tail at z=1/2 gives D_live.

## A convergent exact formula for the separate Bayes constant

Set ℓ_1=1, ℓ_0=0 and
```
ℓ_(j+1) = Λℓ_j − 1_(2 divides j) ℓ_(j/2),   j≥1.
```
These are the normalized left pole weights: they obey the incoming-edge recurrence, and the positive resolvent residue supplies the solution with ℓ_1=1. For h(j)=E[(R−j)_+] from the switching law,
```
TV−TV_m = D_Bayes (Λ/3)^m + O((Λ′/3)^m),
D_Bayes = (B/ρ) Σ_(j≥1) ℓ_j h(j).
```
Indeed the leading coefficient for the terminal δ_1 is B/ρ by the one-step first-hit identity. The residue is rank one, so the coefficient for any finite terminal bank is that normalization times its ℓ-weight. The extension to h follows by continuity of the residue on the weighted function space used for the pole: truncations converge there because h(j)=O(2^(−j)). Also 0<ℓ_j≤Λ^(j−1), directly from the recurrence and positivity. Thus after j=N the series error is O((Λ/2)^N). This is an amplitude formula for the synthetic switching law, not a prime-gap estimate.
