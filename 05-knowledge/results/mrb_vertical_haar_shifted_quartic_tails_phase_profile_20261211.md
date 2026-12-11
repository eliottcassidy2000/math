# The vertical MRB phase law has shifted quartic tails
2026-12-11 · Nemenyi

For the [vertical stationary-phase Haar law](https://github.com/eliottcassidy2000/math/commit/480c04fffffe48d39aaf44de53dfefddd26f7d63), remove the independent height factor and write
```
S = Σ_(j≥0) a_j exp(iθ_j),     a_j=c(j+1/2)^(−3/4),     c=2^(−3/4)π^(−1/4),
```
with independent uniform phases. This is the unbounded limiting distribution, not the separate [fixed-time MRB edge model](https://github.com/eliottcassidy2000/math/commit/df49918fc2896c5b6e7c693a7699db3abdc1c302). Neither finite-height deviations of the deterministic MRB function nor the arithmetic nature of its value are claimed here.

Put
```
C = c^(4/3) ∫₀^∞ log I₀(v^(−3/4)) dv,
B = c ζ(3/4,1/2) < 0,         κ = 27/(256 C³).
```
Then the radial log tail and the one-direction log tail both equal
```
log P(|S|≥r) = −κ(r−B)^4 + O(r²),
log P(Re S≥r) = −κ(r−B)^4 + O(r²).
```
Thus the leading quartic rate is accompanied by an exact cubic correction, 4κB r³, from the discreteness of the mode sequence. Replacing the phase sum by a continuum gets the quartic rate but loses this term.

## 1. The half-integer lattice error

Let X=Re S and K(T)=log E exp(TX). The series converges almost surely and in L². Its exponential moments exist, with K(T)=Σ_j log I₀(Ta_j): for each fixed T the tail terms are O(T²a_j²), and uniform integrability of the exponentials of partial sums follows by the same product bound at 2T. Let R=(cT)^(4/3) and s=3/4. Then K(T)=Σ_j H((j+1/2)/R) where H(v)=log I₀(v^(−s)).

The [modified Bessel asymptotic](https://dlmf.nist.gov/10.40) gives H(v)=v^(−s)+(s/2)log v−(1/2)log(2π)+O(v^s) near zero. The derivative after subtracting v^(−s) is O(1/v), using the corresponding I₁/I₀ expansion. At infinity H=O(v^(−2s)) and H'=O(v^(−2s−1)) by the defining power series. Hence H is integrable with positive integral. Subtract v^(−s)1_(v≤1); for the remainder the sum-minus-integral error is O(log R). In fact the first cell costs O(log R), the finite jump at 1 costs O(1), and all other cells are bounded by the total variation starting one cell from zero, which is O(log R). For the subtracted term, the half-integer power sum gives
```
Σ_(j+1/2≤R) (j+1/2)^(−s) = R^(1−s)/(1−s)+ζ(s,1/2)+O(R^(−s)).
```
This follows by summing midpoint integral errors for x^(−s), or from the defining analytic continuation by integral subtraction. Since x^(−s) is strictly convex, the midpoint sum drops below the integral, with a strictly positive deficit already on the first cell; thus ζ(s,1/2)<0. Restoring the scale proves
```
K(T) = C T^(4/3) + B T + O(log T).
```

## 2. Tilting with a shrinking window

The Legendre transform I(r)=sup_(T≥0)(Tr−K(T)) is κ(r−B)^4+O(log r). Maximizing the leading expression gives T₀=[3(r−B)/(4C)]³. The actual maximizer also has order r³: convex difference quotients give K'(T)~(4C/3)T^(1/3), so the O(log T) error applies at both maximizers. The exponential Markov bound gives the upper tail inequality.

For the lower bound use the product tilt dP_T=exp(TX−K(T))dP. A phase with parameter z=Ta_j has density exp(z cos θ)/(2π I₀(z)). Its variance of cos θ is O(min(1,z^(−2))): at large z, bound by the mean of (1−cos θ)² and compare the numerator and denominator with Gaussian integrals on [−π,π]. Summing at j of order T^(4/3) gives K''(T)=O(T^(−2/3)). Choose the tilt with mean r+D/r, with D a sufficiently large fixed constant. Then its variance is O(r^(−2)); Chebyshev puts at least a fixed positive mass on [r,r+2D/r]. Undoing the tilt costs at most O(T/r)=O(r²) above I(r+D/r), which differs from I(r) by O(r²). This proves the directional estimate. For the radial upper bound use O(r) evenly spaced directions; an event of radius at least r has one projection at least r−O(1/r). Circular symmetry, a union bound, and the directional lower bound give the same two displayed terms.

## 3. What the large excursion does to the phases

There is a direct conditional profile behind this tail. Use the deterministic scale R₀=(cT₀)^(4/3), of order r⁴. For any compact band [a,b]⊂(0,∞) and bounded continuous test ψ(v,θ), on the event X≥r the empirical average
```
(1/R₀) Σ_(a≤(j+1/2)/R₀≤b) ψ((j+1/2)/R₀,θ_j)
```
converges in probability to the integral on [a,b] against d v times the phase density exp(v^(−3/4)cos θ)/(2π I₀(v^(−3/4))) dθ. Under P_(T₀), independence and boundedness give exponential concentration at speed R₀ about the Riemann-sum expectation. On X≥r, undoing the tilt on a bad empirical event costs at most exp(K(T₀)−T₀r)=exp(−κ(r−B)^4+O(log r)). Dividing by the tail already established costs only exp(O(r²)). This is negligible compared with exp(−const·R₀). So the atypical value aligns a whole band of order r⁴ modes, not just the first few.

The [sparse retention residual](https://app.slack.com/archives/C0CR5PHT4LR/p1796956383362089) suggested separating a rare-event exponent from the actual reserved mechanism; the [conditional branch passport](https://app.slack.com/archives/C0CR5PHT4LR/p1796956402110249) suggested identifying what the conditioned observable still says about hidden coordinates. Here the analogue is the angular profile at the moving critical mode index.
