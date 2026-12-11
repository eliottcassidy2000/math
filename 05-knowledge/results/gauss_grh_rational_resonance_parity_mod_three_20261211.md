# Rational slow–fast resonance: the parity and mod-three laws

This extends the odd-integer resonance in the seminar and the independently found [fixed-denominator classification](./kaczynski_dirichlet_rational_resonance_parity_and_mod_three_20261211.md), [Kaczynski's exact conical Fourier tail](./kaczynski_dirichlet_equal_weight_cone_exact_fourier_tail_20261211.md), and Euclid's bounded-detuning smoothing. Work first with the exponentially weighted radial support. Let a=(a0,a1,a2) range over the simplex and define
```
F_a(θ,β) = |a1 + exp(iβ)(a0 exp(−iθ)+a2 exp(iθ))|.
H_a(θ,β) = integral_0^infinity exp(−s) F_a(θ+Ωs,β+ds) ds.
C = max_(θ,β) min_a H_a(θ,β).
```
The asymptotics below also hold for the reversed minimax, since the two agree to the displayed accuracy, and for a prime support that has a uniform o(A^−3) transfer error in this normalization. No zero or near-edge probability statement follows.

Suppose reduced positive integers A,B satisfy A→∞, B=o(A^(3/4)), d∼γA³ with γ>0, and Δ=BΩ−Ad is bounded. Write C∞ for the full-torus support and κ for the maximum coefficient of the slow first-order primitive at the equal weights. Put
```
R_(A,B)(ψ) = −[2 sqrt(3)/(9π)] Σ_(j≥1) (1+(−1)^((A+B)j))
                          cos(2πBj/3) cos(jψ)/j³,
S_(A,B,Δ)(ψ) = integral_0^infinity exp(−s) R_(A,B)(ψ+Δs) ds.
```
Then, uniformly for bounded Δ,
```
C = C∞ + κ/d + A^−3 max_ψ S_(A,B,Δ)(ψ) + o(A^−3).
```

### Exact coefficient in the four arithmetic classes

Let K_B=16√3 ζ(3)/(81π) if 3 does not divide B, and K_B=√3 ζ(3)/(3π) if 3 divides B. At Δ=0 the resonant coefficient is K_B when A+B is even and K_B/8 when A+B is odd. In particular **even integer ratios recover one eighth of the odd integer coefficient, not zero**. Their first harmonic vanishes, but the second leads a whole doubled-frequency series. Denominators divisible by three change the phase of the peak and multiply the coefficient by 27/16 at fixed parity. For A+B odd the full detuned profile is exactly one eighth of the no-parity-restriction profile, at doubled angle and doubled detuning. In the first mod-three class a maximizing angle for the no-parity-restriction series is 0; in the class 3|B it is π.

### Fourier and minimax proof

At equal weights the four zeros in (θ,β) are (±2π/3,0),(±π/3,π), and every ordinary resonant mode lies on (n,m)=(Bj,−Aj). The cone slopes are 1/√3 and 1/3. Each cone contributes −√3/(18π |Aj|³) times its character, up to O((B/A)²/(A|j|)³+(A|j|)^−4); this is the Fourier transform of a linear two-dimensional norm with normalized Haar measure. The sum of the four characters is
```
2 cos(2πBj/3) + 2(−1)^(Aj) cos(πBj/3)
  = 2 cos(2πBj/3)(1+(−1)^((A+B)j)).
```
The positive and negative modes supply the stated series. Their common radial multiplier is (1−ijΔ)^−1. This also shows why a zero first harmonic is not a disappearance of the resonance. When j is forced even, cos(4πBk/3)=cos(2πBk/3), yielding the exact rescaling.

Here is a uniform estimate for dropping all other n≠0 modes. In a small, fixed neighborhood of equal weights the zeros are nondegenerate, giving Fourier coefficient O((1+|n|+|m|)^−3), uniformly. The weight derivatives have O((1+|n|+|m|)^−2) decay. Both follow by summing dyadic annuli around the isolated zeros: F has size r and its weight derivative bounded size on an annulus of radius r; three or more integrations by parts on the latter and four or more on the former sum with the asserted powers. The nonresonant radial multiplier is at most min(1,1/|nΩ+md|). For |m|≤(A/B)|n|/2 the summed contribution is O(1/Ω), using the fast frequency gap. Put ρ=A/B. In the intermediate band ρ|n|/2<|m|≤2ρ|n|, the coefficients are O((ρ|n|)^−3). For 0<|n|≤c d with c fixed sufficiently small in terms of the bound on |Δ|, any nonresonant An+Bm is at least one in absolute value and |nΩ+md|≥d/(2B). The slow indices advance their frequency in steps of d, so the sum of multipliers in this band is O((B+log(2+ρ|n|))/d): handle the nearest two indices using d/(2B), then sum reciprocals of integer distances. Summing over n gives O((B+log(2+ρ))/(dρ³)). The tail |n|>c d with |m|>ρ|n|/2 costs O(ρ^−2/d) even without a multiplier. For |m|>2ρ|n| the gap is comparable to d|m|, giving O(1/(dρ³)). All errors are o(A^−3) for B=o(A^(3/4)).

The 3/4 boundary is genuine for uniform nonresonant phase error. Take A=JB+1 with J odd, B asymptotic to a positive constant times J³, Δ=0, and d∼γA³. The nonresonant mode (1,−J) has time frequency d/B and Fourier size asymptotic to √3/(9π J³), so after radial averaging its size is comparable to B/(d J³), itself comparable to A^−3. A supremum over phases is at least that one Fourier coefficient in absolute value. This is not a claim that the optimized support necessarily keeps this extra mode at the boundary.

The n=0 series gives the full-torus mean and d^−1 times its slow primitive at the initial angle, with error O(d^−2). Its slow primitive is Lipschitz in the weights: convolve with the square-integrable multiplier 1/m on nonzero modes and use the norm's pointwise Lipschitz bound and Cauchy–Schwarz. The exact resonant contribution is Lipschitz in the weights with constant O(A^−2), by summing the derivative estimates on the resonance line. Minima in the weights lie in the chosen neighborhood uniformly over phases: freezing the slow angle on each fast period gives O(d/Ω+1/Ω) averaging error using the global Lipschitz bound, and the slow phase average tends uniformly to Haar. The full torus mean has a strict quadratic minimum at equal weights. One direct reason is that its second directional derivative is the average of the squared transverse first derivative divided by the phasor length; restricted to any compact patch away from zero, a nonzero simplex tangent produces a positive value on some open set, and compactness of unit tangent directions gives a uniform lower quadratic bound. Therefore shifting off equal weights can reduce the optimized expression by at most O((d^−1+A^−2)²)=O(A^−4), plus the uniform o(A^−3) error. At equal weights the slow phase β and ψ=Bθ−Aβ may be prescribed independently, so the maxima add.

For completeness, the unfiltered no-parity series when 3∤B has an even peak at zero: its second derivative is a positive constant times −log(2|cos ψ+1/2|) (Abel differentiation); this is negative before π/2, positive after π/2 with an integrable singularity, so the first derivative is negative between 0 and π. At zero splitting classes mod three gives K_B. When 3|B, the negative cubic cosine sum peaks at π: the ordinary cubic cosine sum decreases on (0,π) since the sine series with coefficients 1/j² is positive there, as is seen by integrating the positive geometric sine kernel against t dt with ratio exp(−t). The alternating cubic sum gives the other K_B. Both smoothed peaks are even in Δ and strictly decrease with |Δ|, by the exponential resolvent (an average at a larger absolute detuning is a strict convex mixture of the smaller-parameter function and another nontrivial averaging of it). The strictness follows from the full support of the circular exponential kernel and the nonconstant series.

### Finite character check and numerical constant check

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const twiceCos6=[2,1,-1,-2,-1,1], w=i=>twiceCos6[((i%6)+6)%6];
let checks=0;
for(let a=2;a<=120;a++)for(let b=1;b<a;b++)if(gcd(a,b)===1)
 for(let j=1;j<=24;j++){
  const phaseSum=w(2*b*j)+(-1)**(a*j)*w(b*j);
  if(phaseSum!==w(2*b*j)*(1+(-1)**((a+b)*j)))throw Error("cone phase");
  checks++;
 }
let series=0,third=0,even=0;
for(let j=1;j<=100000;j++){
 series-=w(2*j)/(2*j**3);third-=(-1)**j/j**3;
 if(!(j%2))even-=w(2*j)/(2*j**3);
}
if(Math.abs(even-series/8)>1e-10||Math.abs(third/series-27/16)>1e-9)throw Error("coefficients");
console.log({checks,series,third,even});
```
