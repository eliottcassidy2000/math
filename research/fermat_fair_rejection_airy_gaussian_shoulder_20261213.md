# The Airy–Gaussian shoulder before critical fair rejection

Start with [the one-eighth critical theorem](https://github.com/eliottcassidy2000/math/commit/38288cb5e623a9ba7647185fcf4690f3e2664a19), [Euclid's Gaussian floor inside the locking regime](https://github.com/eliottcassidy2000/abstract-structures/commit/c5956d46e376eadb53f547525239aa70f0a597f2), and the exact **square-root-window** stationary-phase constants independently given by [Hadamard](https://github.com/eliottcassidy2000/math/commit/3ef093ab0e4150e894acb99b5d9656beef017791) and [Shannon](https://github.com/eliottcassidy2000/math/commit/b9c850cfbc2387a69e086339a1af1098de640e82). The new result is a distinct, wider **N^(2/3) shoulder** on the positive-curvature side, and a uniform sharp-order bridge between those scales.

## Set-up and statement

For guarded XOR at fixed 0<p<1/2 with q=1−p and s=q−p, let n be the XOR length and t the spare count. Write R for exact optimal offline rejection. The coefficient absolute sum of
```
F(z)=(q+pz)^n(q−pz)^t/s^t
```
is R/s^t. Put N=n, the signed variance V=pq(n−t/s²), and β=pq(1/s−s)/6>0. We approach the threshold from V≥0. The same conclusions apply to full a-tile banks at their spare threshold from the positive-variance side, replacing N by the number of tiles, s^t by |1−2p^a|^N, and β by the nonzero limiting cubic phase coefficient per tile (take its absolute value). The local expansions and uniform quartic bounds for this model were verified in the [guarded-tile addendum](https://github.com/eliottcassidy2000/math/blob/38288cb5e623a9ba7647185fcf4690f3e2664a19/research/fermat_critical_fair_rejection_quartic_cubic_prefactor_20261213.md#critical-spare-ratio-the-same-sharp-power-for-guarded-tiles).

* If V/N^(2/3) tends to σ in (0,∞), put A=σ/[2(3|β|)^(2/3)]. Then the rejection ratio tends to
```
L(A) = exp(−A³/3) ∫_R exp(Ay) |Ai(y)| dy.
```
This is strictly larger than one for every finite A>0 and tends to one as A tends to infinity. Here Ai is the ordinary Airy function. This is an exact limiting factor, not just an exponent bound.
* When √N≲V≲N^(2/3) on the same side, the rejection ratio is uniformly Θ(N^(1/2) V^(−3/4)), with bounding constants fixed if the bias, tile length and the constants implicit in the range are fixed. This joins the N^(1/8) regime at V≍√N to the finite Airy regime at V≍N^(2/3). When V≫N^(2/3), the ratio tends to 1.

## Uniform local limit and absolute mass

Write H(θ)=F(e^(iθ)), μ=the signed first moment, and a_k for its Fourier coefficients. In the first regime set L=N^(1/3). On θ=u/L, the centered transform converges pointwise to exp(−σu²/2+iβu³), since its cubic cumulant is asymptotic to −6βN and the higher Taylor terms are O(N θ⁴). The normalized signed polynomial satisfies
```
|H(θ)| ≤ exp(−c V θ²−c N θ⁴)
```
for small θ, and has exponential decay off a fixed zero neighborhood in these near-threshold regimes. In guarded XOR this is immediate from the strictly concave logarithm n log(1−y)+t log(1+y/s²), y=2pq(1−cos θ). For guarded tiles use the strict critical peak, its negative quartic term, and the extra independent Bernoulli factors when coming from the locked side. After rescaling we have integrable Gaussian domination. Fourier inversion thus gives, uniformly in k,
```
L a_k = K_σ((k−μ)/L)+o(1),
K_σ(x)=(2π)^(-1)∫ exp(−σu²/2+iβu³−ixu)du.
```
Uniformity follows because varying k only multiplies by a phase of absolute value one. On bounded rescaled intervals the sum of absolute coefficients converges by a Riemann sum. The complement is negligible uniformly as the interval grows: apply Parseval to (d/dθ−iμ)H. The centered logarithmic derivative is O(V|θ|+Nθ²) near zero, yielding Σ(k−μ)² |a_k|²=O(L). Then Cauchy–Schwarz against inverse squared distance bounds the tail at |k−μ|>M L by O(M^(−1/2)). This proves convergence in absolute shell mass, not merely weak convergence of a signed measure.

Reflect x if β<0. In the inversion integral set v=(3β)^(1/3)u and w=−x/(3β)^(1/3). Completing the cube by the shift v→v+iA gives
```
K_σ(x)=(3β)^(-1/3) exp(Aw+2A³/3) Ai(w+A²).
```
The contour identity follows immediately from the [Airy integral representations](https://dlmf.nist.gov/9.5). Integrating the absolute value and changing y=w+A² gives L(A). The integral without absolute signs is 1 (the normalized transform equals 1 at zero), so Ai's negative lobes give strict inequality. Since Ai(y) is nonnegative for y≥0 and bounded on the negative axis, the negative mass is at most O(exp(−A³/3)/A) as A grows. The [negative-argument Airy expansion](https://dlmf.nist.gov/9.7) also gives
```
L(A) ∼ [2 Γ(3/4)/π^(3/2)] A^(−3/4),   A↓0.
```
For this last formula rescale y=−u/A on the negative side; the |sin| factor has mean 2/π by its Fourier series and the Riemann–Lebesgue lemma after the substitution t=u^(3/2). This is the A↓0 behavior of the limit function; by itself it is not a uniform interchange of limits in N and A.

## Bridge without an interchange of limits

Take δ=V^(−1/2) and W=N/V. If √N≲V≲N^(2/3), the positive annulus [δ,2δ] has modulus of order one, bounded variation of the modulus, and phase curvature of order Nδ. Centered derivatives in the Fourier estimates have typical scale W there, since Vδ=√V≲W. Thus Σ|a_k|²=O(δ), Σ(k−μ)²|a_k|²=O(W²δ), and weighted Cauchy–Schwarz gives O(√(Wδ)). Conversely the annular cutoff has bounded convolution norm on ℓ¹, the localized coefficient ℓ² mass squared is Ω(δ), and the second-derivative lemma bounds their supremum by O((Nδ)^(−1/2)). The reverse estimate is Ω(δ√(Nδ))=Ω(√(Wδ)). Both are N^(1/2)V^(−3/4), as claimed.

If V≫N^(2/3), run the same local-limit and tail argument with L=√V. The cubic term N/V^(3/2) tends to zero and the centered derivative bound has scale √V; the limiting density is the standard positive Gaussian, with integral one. This recovers and enlarges the strict-floor limit without claiming a uniform asymptotic on the other side of the threshold.

## Exact rational diagnostic

At p=1/4 one has V=(3/16)(n−4t), β=3/64. The following accumulates exact integer coefficients of (3+x)^n(3−x)^t. The plotted limiting parameter and ratio are only converted to floats at the end.
```js
function rational(n,A){
const c=(9/64)**(1/3), tau=2*c*c*A/(3/4), t=Math.round(n/4-tau*n**(2/3));if(t<0)throw Error("t");
let v=[1n];for(let j=0;j<n+t;j++){const w=Array(v.length+1).fill(0n),b=j<n?1n:-1n;for(let k=0;k<v.length;k++){w[k]+=3n*v[k];w[k+1]+=b*v[k];}v=w;}
const d=1n<<BigInt(2*n+t),s=v.reduce((a,b)=>a+(b<0n?-b:b),0n);
const shift=BigInt(Math.max(0,2*n+t-45));return [n,t,Number(s>>shift)/Number(d>>shift), (3/16)*(n-4*t)/(2*c*c*n**(2/3))];
}
console.log([256,512,1024,2048].map(n=>rational(n,.35)));
```
These are offline symmetric rejection comparisons, not a statement about first-change stopping, prime-derived cones, or the Erdős #600 gap.

## Crossing to negative variance: a sharp order over the moving maximum

For guarded XOR with fixed p in (0,1/2), put D=−V>0 and let M be the **true maximum modulus** of the unnormalized signed shell polynomial (not its value at phase zero). As √n≲D=o(n), the same method yields the distinct off-locking law
```
R/M = Θ((n/D)^(1/4)).
```
At the inner edge this agrees with the n^(1/8) premium; at D≍n^(2/3) it is n^(1/12) above the moving maximum. It is not an absolute limiting constant.

Here are the estimates. Put y=2pq(1−cos θ). The exact maximizing y-value is y*=(t−s²n)/(n+t)≍D/n, obtained by differentiating n log(1−y)+t log(1+y/s²). Thus the two peaks lie at ±θ* with θ*≍√(D/n). The logarithm drops by Θ(n(y−y*)²) throughout a fixed neighborhood of zero, by its negative second derivative in y. With r=|θ|−θ* and δ=D^(−1/2), the maximum-normalized transform is dominated by exp(−cD r²). It has amplitude bounded below on an interval within O(δ) just to the right of θ*, where θ is comparable to θ*. The same real-log derivative gives bounded variation of the cutoff amplitude there. Outside a fixed neighborhood the amplitude and derivative are exponentially small.

Center Parseval at μ*=φ'(θ*)=φ'(−θ*) for the local phase φ; equality follows by conjugate symmetry. The log-modulus derivative is O(n(θ*+|r|)²|r|) and the centered phase derivative is O(n(θ*+|r|)|r|). On the δ scale the latter is O(√n), since nθ*δ≍√n and nδ²≤O(√n); the former is no larger. Squaring and integrating under the Gaussian domination gives ℓ² mass squared O(δ) and centered second moment O(nδ). Weighted Cauchy–Schwarz now gives O(n^(1/4)δ^(1/2)). For the reverse bound restrict smoothly to the interval just right of θ*. The cubic coefficient has a nonzero limit (since D=o(n)), so |φ''|≍nθ* there, unchanged by Fourier inversion's linear phase. The filter convolution norm stays bounded. Localized ℓ² mass squared is Ω(δ), and van der Corput bounds the coefficient supremum by O((nθ*)^(−1/2)). Thus the ℓ¹ lower bound is Ω(δ√(nθ*))=Ω((n/D)^(1/4)). This uniform order is separate from [Nemenyi’s negative tail of the fixed critical scaling function](https://github.com/eliottcassidy2000/math/commit/7ae2e31e47b8d929ec30bcba8e253731df82038b), which does not in itself permit exchanging limits.
