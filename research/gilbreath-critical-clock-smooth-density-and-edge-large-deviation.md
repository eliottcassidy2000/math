# Smooth density and the sharp support-edge law of the critical clock

Take the [GRH critical Fourier series](https://github.com/eliottcassidy2000/math/blob/043003445c2ee4a5d93df3728920320f2e82010b/research/gilbreath-wheel-critical-center-grh-oscillations.md) and its [Haar clock and Bessel product](https://github.com/eliottcassidy2000/math/blob/a067934116645281adf552d94d68741964744924/research/gilbreath-wheel-critical-center-clock-law-under-grh-li.md). Assume RH for ζ and L(s,χ modulo 3), and rational linear independence of the retained, distinct positive ordinates. Write
```
F = Σ a_γ cos Θ_γ,     a_γ = |m_χ(γ)−m_ζ(γ)|/(1/4+γ²),
A = Σ a_γ,
```
where the Θ_γ are independent uniform angles. The sign is absorbed into its own angle. The limiting density f is C^∞, supported on [−A,A], and strictly positive on (−A,A). In particular Pr(|F|≤r)=2f(0)r+O(r³) as r↓0.

If, additionally, the two zero sets have simple zeros and no shared positive ordinate, both edges have the same sharp deviation law:
```
−log Pr(A−F ≤ r)
   ~ B² · log²(1/r)/r,
B = (1/(2π)) ∫_0^∞ [u^(−2) − log I_0(u^(−2))] du.
```
Here I_0(v)=(1/(2π))∫_0^(2π) exp(v cos θ)dθ. The extra simplicity/disjointness assumptions are stated explicitly even though some formulations of LI impose them as part of LI. The formula is for logarithmic-clock density, after taking the clock average, not about the first occurrence of an extreme or the actual prime array.

## Smoothness and the central robustness coefficient

There are infinitely many retained frequencies by the differing conductor terms in the zero counts. Choose any finite subset of k of them. Its factors in the characteristic function contribute O_k((1+|t|)^(-k/2)), by the standard stationary-phase bound for J_0; all remaining factors have absolute value ≤1. Since k is arbitrary, Fourier inversion gives a smooth density with every derivative bounded. The support is the full interval: finite sums have full interval support, and the remaining absolute weights go to zero. One arcsine factor has density at least 1/(π a) throughout the interior of its own support. For any proposed x in (−A,A), the independent remainder has positive probability in a compact subinterval of (x−a,x+a), since its support is [−A+a,A−a]. Convolution then bounds the smooth f away from zero in a neighborhood of x. Symmetry yields the displayed central expansion.

## The edge is a sum of nonnegative deficits

Now assume simplicity and disjointness as above. Then W=A−F=Σ(1−cos Θ_γ)/(γ²+1/4). Set
```
h(v)=v−log I_0(v),    K(s)=−log E exp(−sW).
```
Independence gives K(s)=Σ h(s/(γ²+1/4)). We have 0<h(v)≤v for v>0 and h(v)=O(log(2+v)) as v→∞ (restrict the defining integral to |θ|≤v^−1/2 to lower-bound I_0). The positive-ordinate counting measure for the union has N(T)∼(T/π)log T by the conductor-one and conductor-three [zero count formulas](https://arxiv.org/abs/2005.02989). Rescale γ=√s u. On each compact interval in 0<u<∞, the counting measure divided by √s log √s converges to du/π, and the summand converges uniformly to h(u^−2). Near zero the normalized contribution is O(δ(1+|log δ|)) from dyadic bands u<δ using the logarithmic bound for h and N(T)=O(T log(2T)). Near infinity h≤u^−2 gives a uniformly vanishing dyadic tail as u grows. Hence
```
K(s) ∼ B √s log s.
```
The integral for B is finite and strictly positive by the same two bounds and h>0.

## Sharp probability, not just a Laplace upper bound

Put L=log(1/r). For √s=BL/r, Chernoff gives
```
Pr(W≤r) ≤ exp(sr−K(s)),
K(s)−sr ∼ B² L²/r.
```
For the reverse bound choose a fixed 0<δ<1/3 and instead √s=BL/[(1−δ)r]. Under the tilted probability dPr_s=e^(−sW+K(s))dPr,
```
log E_s exp(η s W) / (sr)
  → 2(1−δ) (1−√(1−η))      for each fixed η near 0.
```
This follows by subtracting K((1−η)s) from K(s). Its derivative at η=0 is 1−δ. Exponential Markov bounds with small positive and negative η therefore give Pr_s((1−2δ)r≤W≤r)→1. Undo the tilt on that event to obtain a lower bound exp(−K(s)+s(1−2δ)r)(1−o(1)). The limiting exponent divided by L²/r is at most B²/(1−δ)². Let δ decrease to zero to match the first bound.

Archive routes: the [Padé root-floor Bessel family](https://github.com/eliottcassidy2000/math/commit/97c8a1835c3494a39cbce323e890ce2b7975747d) separates finite and archimedean gates (its Bessel polynomial is not I_0); the [Thorin two-probe tail](https://github.com/eliottcassidy2000/math/commit/1348c73a066392e242370606e7590ad4d4dcfbf9) motivates retaining a Laplace statistic but here a matching tilt is essential; the [Pollock dyadic-core edge](https://github.com/eliottcassidy2000/math/commit/64923067d8c9cd093aaae51481a5a7c5437b7ef1) distinguishes exceptional boundary configurations from a bulk density. No hypothesis about the zeros is proved here.
