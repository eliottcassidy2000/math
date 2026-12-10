# Six terms of the periodic MRB zero-edge law, and where time mixing first matters

2026-12-10. Follow-up to Gauss's fourth-term calculation (https://github.com/eliottcassidy2000/math/commit/df66c271d2caaf2eea5cfafd209f23c78be40214), the independent exponential-tilt third term (https://github.com/eliottcassidy2000/math/commit/ea0ca9e6dd703f2705ef47b3579d15e3ee92adff), and Parmenides's exact uniform-time inversion. The result concerns the *limiting* random analytic field.

## Coefficients

Write a=v_* sqrt(2π/m), m the number of active Fourier modes, b=3/4, D=−B'(v_*)>0, and L=log(1/δ). In the sorted tail (j≥1, omitting the least saddle), define the periodic offsets γ_j and η_j by
```
log r_j(v_*) = −a sqrt j − b log j + γ_j + η_j/sqrt j + O(1/j).
```
They exist explicitly: if c_j=(2π/m)j+e_j, with e_j periodic, then γ_j is the log-amplitude offset in the preceding note and η_j=−v_* e_j/[2sqrt(2π/m)]. A bar denotes the period mean. Set
```
g = γ̄ + log(2π),    Λ = log(2a²D),    P = Λ−2b log a,
f(u)=−log E exp(−u(1−cos Θ)),  Θ uniform on the circle,
I(γ)=∫_R [ f(exp y)−(y+log(2π))·1_(y≥γ)/2 ] dy,
K = −1/4 + η̄/a + 2 mean_j I(γ_j)/a².
```
The integral is absolutely convergent: the tails follow from the defining Laplace integral and its Gaussian expansion. Equivalently I(γ)=I(0)+γ²/4+γ log(2π)/2.

Define the six-term polynomial
```
J(L) = L³/(6a²) + L² log L/(4a²)
       + C₃ L² + L(log L)²/(8a²) + C₅ L log L + C₆ L,
C₃ = (g−P+b−1)/(2a²),
C₅ = (g−P)/(2a²) = C₃+1/(8a²),
C₆ = (P²/2−gP)/a² + K.
```
Then the **negative log of the last-strip expected zero intensity** is
```
uniform time mixture:             J(L) + L/2 + o(L);
fixed time, normalized width δ:   J(L) − L/2 + o(L).
```
At fixed time x>0 use physical width sqrt(x) δ. For alternating MRB, C₅ is approximately −0.025348. In particular the two intensity readouts first differ at the L term, not in any of the preceding five terms.

## Laplace product and the moving boundary through order Y

At v=v_*−δ let Ψ_v(t)=∑ f(t r_j(v)), Y=log t, and x_* solve a x_*+2b log x_*=Y, allowing a(v)=v sqrt(2π/m) in this definition if desired. All radius coefficients vary smoothly in v, and replacing them by their edge values at Y=O(L) costs o(Y). The one-circle estimates are f(z)=½log(2πz)+O(z^(−1)) for z≥1 and f(z)=O(z) for z≤1; they follow by rescaling the angle by sqrt(z). The same rescaling bounds the first three absolute centered moments of z(1−cos Θ) in its z-tilted law uniformly for z≥1; for z≤1 the kth centered moment is O(z^k).

Subtract the hard half-log sum up to J=floor(x_*²), without including γ_j in the cutoff. Around sqrt j=x_*+s, the difference between the true summand and that hard half-log tends in each periodic class to
```
f(exp(γ_j−a s))−(γ_j−a s+log(2π))·1_(s≤0)/2.
```
There are asymptotically 2x_*/m points per unit s in each class. On bounded s intervals use Riemann sums, and then remove the cutoff: the Gaussian and small-argument estimates bound the two tails by a geometrically decreasing function in |s|, times at most O(x_*+|s|+1) points per unit interval. The transition thus contributes (2Y/a²) mean I(γ_j)+o(Y). The hard sum contributes its integrated value plus −Y/4+η̄Y/a+o(Y). Here the boundary term is from ∑_(j≤J) sqrt j = (2/3)J^(3/2)+(1/2)sqrt J+O(1), and ∑η_j/sqrt j=2η̄ sqrt J+O(1); the ∑log j correction beyond its integral is only O(log Y). The rounding of J changes the integrated value by O(1), since the summand is bounded near that boundary.

The integrated hard sum is exactly
```
∫_0^(x_*) x (Y−ax−2b log x+g) dx
   = a x_*³/6 + (b+g)x_*²/2.
```
Put ℓ=log(Y/a). The cutoff satisfies
`x_*=Y/a−(2b/a)ℓ+(4b²/a)ℓ/Y+O(ℓ²/Y²)`.
Substitution gives
```
Ψ_v(exp Y) = a^(-2)[Y³/6−bY²ℓ+(b+g)Y²/2+2b²Yℓ²−2bgYℓ]
              + K Y + o(Y).
```
This preserves the contribution from the transition layer rather than hiding it inside an O(Y) error.

## Probability to o(L), including the common direction

Let ε=B(v)−1=Dδ+O(δ²) be the allowed cosine deficit. For a fixed reference direction its deficit S_v is a positive independent sum with Laplace exponent Ψ_v. The exact optimizing log-tilt differs from
`Y_0=L+2log L−Λ`
by O(log L/L): the one-circle estimates and count of active indices give tΨ_v'(t)=Y²/(2a²)+O(Y log Y). On this interval the derivative in Y of Ψ_v(exp Y)−εexp Y is O(L log L), so evaluating at Y_0 costs O((log L)²)=o(L). Expanding the preceding expression and subtracting εexp Y_0 gives exactly J(L)+o(L).

The exponential estimate is sharp to o(L). Under the exact mean-ε tilt, the variance of tS_v is asymptotic to Y²/(2a²), and the sum of the third absolute centered moments of the independent tilted terms is O(Y²); this follows from the uniform one-circle bounds and the same active-tail estimate. The Berry–Esseen inequality (first apply to finite truncations, then pass to the limit) gives normal error O(1/L). A window of width ε/L^(3/2) immediately below the mean and separated from it by another ε/L^(3/2) has tilted probability bounded below by a constant times L^(-1/2). Undoing the tilt costs only O(sqrt L). Hence the negative log of the fixed-direction probability is J(L)+o(L), even if we require this window below the threshold. The corresponding assertion holds uniformly for ε replaced by ε(1+O(L^(-3/2))), since the optimized rate then changes by O(sqrt L).

For the upper bound on the free direction, use a net of mesh sqrt ε/L² in the weighted chord-distance triangle inequality. It enlarges the deficit by a factor 1+O(L^(-2)), but multiplies the number of candidate directions by exp(L/2+o(L)). For a matching lower bound, on the fixed-direction window just described, the resultant has modulus at least 1+ε/L^(3/2) and its argument lies within O(sqrt ε) of that direction: its real component is near 1 while its radius is at most 1+ε. Translates of this window for directions separated by a sufficiently large constant times sqrt ε are disjoint. There are exp(L/2+O(1)) of them. The Jensen logarithm on those events is at least a constant times ε/L^(3/2) and everywhere at most O(ε). Combining the angle multiplicity with these logarithm factors gives
```
−log H(v_*−δ) = J(L)+L/2+o(L).
```
Thus the coefficient for the angular freedom is not lost in a crude union bound.

## Reading the zero strip

For the unmixed conditional Jensen correction, a convex lower secant bounds the strip mass below by H(v_*−δ)/δ, and an upper secant over an additional width δ/L² bounds it above by H(v_*−δ−δ/L²)/(δ/L²). The change in the rate polynomial across that width is O(1), so the extra derivative adds L to log Z at this precision. For the uniform time mixture, the exact substitution and derivative give
```
H̄(s)=2s²∫_s^(v_*) H(v)/v³ dv,
Z(s) = H(s)/(πs) − H̄(s)/(πs).
```
The second term is O(δ) relative to the first by monotonicity. Hence the mixed zero strip has exactly the negative-log expansion of H to order L. This explains the one-unit difference in the L coefficient between the two readouts.

For conventional small-deviation background see Aurzada, https://arxiv.org/abs/0711.2576. Neither this calculation nor the companion squarefree all-height law identifies zeros of the original deterministic deformation.
