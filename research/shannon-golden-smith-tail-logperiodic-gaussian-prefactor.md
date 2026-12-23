# Exact Smith inspection tail: Gaussian width, logarithmic prefactor, and periodic clock

Extends [Euclid's critical-moment theorem](https://github.com/eliottcassidy2000/math/commit/e19a6157f6886983ebea8cda60e51743bed7d0ed) and [Littlewood's independent moment/quenched theorem](https://github.com/eliottcassidy2000/math/commit/6b2a77291196e57d7f07c135fbbd973e62e639f7). Work with either parity ε=0,1 of the stationary marked odd-composition inspection law, not uniform tournaments. Let φ=(1+√5)/2 and
```
P(B=b,R=r)=φ^(−b)/√5, b positive odd, 0≤r<b,
Zε=p^(r+ε/2−b)(1+Σ_{j≥2r+ε}[z^j]P_b(z)),
P_b(z)=tr(M(z)^b)−2z^b,
M(z)=[[a,c z],[c,a z]], a=(p+1)/2,c=(p−1)/2.
```
Fix p≥3. Let z0=√p, λ(z) be the Perron root, ρ=λ(z0)/p>1, g=logρ, s*=logφ/g, and
```
μ=(d/dθ) log λ(z0 exp θ)|θ=0,
σ²=(d²/dθ²) log λ(z0 exp θ)|θ=0 >0,
K=1/(√(2πσ²)(1−1/√p)).
```
For t sufficiently large let x=x(t) be the unique large real solution Kρ^x/√x=t and δ(t) the distance from x to the next odd integer (0≤δ<2). Define the explicit positive, continuous, periodic function on the length-2 circle
```
F(δ)=Σ_{k≥0} φ^(−δ−2k)√(δ+2k).
```
**Theorem:** for both ε,
```
Pr(Zε>t)
 = (σ√(2g)/√5) √x φ^(−x) ( F(δ(t)) + o(1) )
 = (σ√(2g)/√5) K^s* t^(−s*) x^((1−s*)/2) ( F(δ(t)) + o(1) ).
```
The error is uniform in the phase; F is bounded away from zero and nonconstant (the k=0 term has a square-root cusp at δ=0, while the remaining terms have bounded derivatives there). The exact logarithmic prefactor is therefore (log t)^((1−s*)/2), and the oscillation is in the corrected clock x≈(log t+½log log t)/g, not merely a constant times log t.

## 1. Tilted local limit and uniform domination

Write Q_b(z)=tr M(z)^b. The normalized coefficients at positive tilt z0 define a circular two-state Markov weight. For z=z0 exp θ, its Perron-associated stochastic matrix has strictly positive entries and nonconstant state-1 occupation; its second eigenvalue ratio lies in (0,1) because det M(z)=p z>0. Occupation variance per step is π0π1(1+r)/(1−r)>0, where r is that ratio. This equals the second derivative of log λ(z) by differentiating the trace moment generating function asymptotically. In particular the tilt has 0<μ<1, σ²>0.

Fourier coefficient inversion gives, uniformly for (j−μ b)/√b in any compact interval,
```
[z^j]P_b(z) z0^j / λ(z0)^b
 = (1/√(2πσ² b)) exp(−(j−μb)²/(2σ²b)) + o(b^(−1/2)).
```
Details: M(z0e^(iθ)) has analytic dominant eigenvalue near θ=0, log expansion log λ+iμθ−σ²θ²/2+O(|θ|³); other eigenvalue is strictly smaller. Away from 0 mod 2π the spectral radius is strictly below λ(z0): equality in the triangle bound for the positive transfer forces a common phase up to a diagonal similarity, but the two diagonal loops have phases 1 and e^(iθ), so θ=0. Uniform compact spectral gaps and the Gaussian saddle justify dominated Fourier rescaling. Subtraction of 2z^b is exponentially negligible because z0<λ(z0). This is an actual span-one local limit rather than an unmarked CLT.

For later domination one also obtains global bound
```
[z^j]P_b(z) z0^j / λ(z0)^b ≤ C b^(−1/2) exp(−c(j−μb)^2/b)
```
for every j=0,..,b. Indeed choose a small real auxiliary tilt u proportional to (j−μ b)/b, so u stays in a sufficiently small compact interval; bounded log-eigenvalue second derivative gives exponential Chernoff factor exp(−c(j−μb)^2/b), while the same local Fourier bounds uniformly at real tilt u bound every point mass by C/√b. P_b coefficients are nonnegative and bounded by Q_b coefficients, so no cancellation is needed for the upper bound.

## 2. Actual populated marks within one block

Set j0=2r+ε. Apart from the baseline p^(r+ε/2−b)≤1, the mark equals
```
ρ^b Σ_{k≥0} z0^(−k) ([z^(j0+k)]P_b(z)) z0^(j0+k)/λ(z0)^b.
```
On |j0−μb|≤C√b the local limit and geometric k weights yield, uniformly,
```
Zε(b,r)/(Kρ^b/√b)
 = exp(−(2r+ε−μb)^2/(2σ² b)) + o(1).
```
For domination everywhere, shrink c in the coefficient bound if needed, use (j0−μb+k)²≥(j0−μb)²/2−k² and k≤b on nonzero coefficients. The factor exp(c k²/b) is absorbed by half the geometric z0^(−k) decay. Thus Zε≤1+Cρ^b/√b exp(−c'(j0−μb)^2/b) globally (including when j0>b).

Let b−x→v, for fixed bounded v along any sequence of odd b and t→∞. The threshold in normalized units tends to ρ^(−v). Counting r, equivalently j0 in a step-2 lattice, by the uniform central approximation and global bound gives
```
#{r: Zε(b,r)>t}/√b → σ√(2g·max(v,0)).
```
At v=0 the upper count with any positive normalized tolerance goes to zero; for negative v the maximal normalized amplitude tends to1 and the count is zero eventually. At v>0 the interval width in j0 is 2σ√(2g v b), and the step-two lattice halves it. The endpoint r∈[0,b) never clips the Gaussian zone, since 0<μ<1. This also explains why both parity laws have the same leading coefficient despite distinct finite marks.

## 3. Sum over the odd renewal clock

Write b=x+δ+2k with k integer (positive b only). The global bound precludes b<x−C for all large t: for b large fixed and below x the reference ρ^b/√b is increasing, and the constant factor can be overcome by a fixed separation C; finitely small b cannot exceed t. For b≥x−C the same bound confines r to at most C'√b √(1+max(b−x,0)) marks. After dividing by √x and multiplying by φ^(−(b−x)) this is a summable bound in k, independent of t since b/x≤1+(|b−x|/x). Along any convergent subsequence of δ∈[0,2] dominated convergence gives exactly the stated series; if δ=2 use F(2)=F(0) because the k=0 term at 0 vanishes. Compactness then gives the uniform o(1). The stationary law contributes φ^(-x)/√5. This proves the nonconstant phase function and log prefactor, resolving the question not answered by the log-tail exponent alone.

## 4. Exact near-critical moment divergence

For u in a compact positive neighborhood of s*, the same Gaussian local limit and bound give uniformly as b→∞ through odd values:
```
Σ_r Zε(b,r)^u
 ~ K^u ρ^(bu) b^((1−u)/2) (σ/2)√(2π/u).
```
The bounded baseline contribution has a uniformly bounded geometric sum of u-powers, hence is negligible. With η=(s*−u)g and u↑s*, the sum over odd b is an ordinary Riemann sum on step2:
Σ_{b odd} exp(−η b)b^((1−u)/2) ~ (1/2) Γ((3−u)/2) η^(−(3−u)/2).
Because s*<2 (proved in the peer cutoff), the integral is finite near0 and the divergent large b part dominates uniformly. Hence the exact leading singularity is
```
E[Zε^u] ~ [K^s* σ√(2π/s*) Γ((3−s*)/2)/(4√5)]
           [(s*−u)g]^(−(3−s*)/2).
```
The two periodic endpoints wash out in this moment integral. This is a quantitative strengthening of divergence at equality, not merely an exponent test.

## Prior structural roots
- [Golden guarded Chan–Pak log-periodic height profile](https://github.com/eliottcassidy2000/abstract-structures/commit/b5d05fd84c5f9b251b1539b2e9913c1f2336b0f1) already showed a nonconstant golden periodic amplitude; here the mark count in a Gaussian window changes the clock by half a logarithm, and the function is a different explicit square-root lattice sum.
- [Moving Jordan saddle](https://github.com/eliottcassidy2000/abstract-structures/commit/5798e6c96a51256a0720b98d0944ce1f28e39a17) separates physical counts from extreme labels using a tilted exact-mass local limit; the same distinction here determines 1/√b peak versus √b marked width.
- [Marked nilpotent renewal determinant](https://github.com/eliottcassidy2000/abstract-structures/commit/e99b31deb39d7636acedddb929802e3a2ba80141) differentiates weighted from unweighted seam frequencies; the present weighted transfer uses actual mark widths, preventing an artificial b-factor in the power tail. This is a stationary profile statistic, not a law about prime occurrence, and does not solve Chan–Pak or a complexity conjecture.
