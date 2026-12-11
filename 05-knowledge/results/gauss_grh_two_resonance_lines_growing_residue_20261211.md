# A second resonance survives when a growing rational line nears an integer

This extends the [one-line growing-denominator theorem](./gauss_grh_rational_resonance_parity_mod_three_20261211.md) and Euler's concurrent calculation for A=JB+1 and odd J. The residue can itself grow and the two surviving profiles need not have the same parity. The result is for the exponentially weighted radial support, or a prime model with uniform transfer error o(A^−3).

Take positive integers J,B,r with gcd(B,r)=1,
```
J→∞,  r=o(J^6),  B/(r J³)→b∈(0,∞),
A=JB+r,   d/A³→γ∈(0,∞),   Δ=BΩ−Ad bounded.
```
Let R_(A,B) and S_(A,B,Δ) be the rational cone profile and its exponential smoothing in the linked note. Let T_J be the mean-zero periodic primitive of −R_(J,1). Then the optimized radial support satisfies
```
C = C∞ + κ/d + A^−3 [max S_(A,B,Δ) + (b/γ) max T_J] + o(A^−3).
```
The second peak is strictly positive. In particular it survives for **even** J, where T_even(φ)=T_odd(2φ)/16, so it is one sixteenth of the odd-J peak, rather than one eighth or zero. Passing to subsequences of fixed parity is unnecessary: use the matching profiles at each value. The odd peak has the convergent sine representation
```
T_odd(φ) = [4√3/(9π)] Σ_(j≥1) cos(2πj/3) sin(jφ)/j⁴.
```

## Separate the two Fourier lines

The exact rational direction (n,m)=(Bj,−Aj) has frequency jΔ and contributes A^−3 S_(A,B,Δ). The distinct integer line (n,m)=(j,−Jj) has frequency jL with L=(rd+Δ)/B→∞. At equal weights the cone coefficients along that line give J^−3R_(J,1) at leading order before radial filtering. Since (1−ijL)^−1=i/(jL)+O((jL)^−2), the contribution is J^−3 L^−1 T_J(φ)+o(A^−3). Indeed J^−3/L is asymptotic to (b/γ) A^−3, and the conical remainder after summing the filtered modes is O(J^−4/L); the next multiplier term costs O(J^−3/L²). The cosine parity filter for even J forces j to be even, and the extra factor 1/j for the primitive explains the factor sixteen. Each profile has a nonzero harmonic and zero mean, so its maximum is positive.

To estimate the other modes, write k=m+Jn, so the phase speed is d(k+rn/B)+nΔ/B. Far from |m|∼J|n|, use the O(1/Ω) and O(1/(dJ³)) bounds from the one-line proof. In the remaining band, the cubic coefficient is O(J^−3 |n|^−3). For |n|≤B/(3r), the non-integer-line modes k≠0 have multipliers with sum O(log(2+J|n|)/d) for each n, because the offset |rn/B+nΔ/(Bd)| is bounded away from one. For B/(3r)<|n|≤c d, with c fixed sufficiently small for the bounded Δ, the nonrational modes have frequency at least d/(2B), and all but the nearest two are spaced in steps of d. The band contribution, after summing n, is at most
```
O( J^−3 log(2+J)/d + J^−3 (B/d) (r/B)^2 ).
```
Here the logarithmic term may be summed over all n using |n|^−3. The second term is O(A^−3 r/J^6)=o(A^−3) under the hypothesis. For |n|>c d, even summing the cubic tail without any radial multiplier costs only O(J^−2/d)=o(A^−3). These arguments are uniform over nearby weights, because the cone derivative estimates are uniform there.

## Neither angle forces a loss in the other term

Write β for the slow phase, φ=θ−Jβ for the competing phase, and ψ=Bθ−Aβ=Bφ−rβ for the exact rational phase. Fix β at a maximum of its slow primitive. Among the B preimages of a chosen maximizing ψ, use the φ closest to a maximizer of T_J; this moves it by at most π/B. The competitor is uniformly Lipschitz (the sine coefficients are O(j^−4)), so this costs o(A^−3). The matching upper bound is the sum of the separate maxima.

The unequal-weight mean has the same quadratic minimum at the equal weights as in the one-line proof. The weight-Lipschitz constants of the two line corrections are O(A^−2) and O(J^−2/L); the latter is O(J A^−3). Both squared costs are o(A^−3), as is that of the O(d^−1) slow correction. An initial coarse fast averaging confines all minima to the uniform conical neighborhood. Thus minimizing over weights, whether before or after optimizing phases, does not alter either cubic peak.

## Reproduction

The following character replay checks the even/odd rescaling exactly. The optional quadrature computes the odd peak; its omitted Fourier tail is O(M^−3), and a grid with step h gives an upper error at most (h/2) times the derivative coefficient sum.

```js
let checks=0;
const cos6=[2,1,-1,-2,-1,1], c=i=>cos6[((i%6)+6)%6];
for(let J=1;J<=100;J++)for(let j=1;j<=512;j++){
 const phases=c(2*j)+(-1)**(J*j)*c(j);
 const expected=c(2*j)*(1+(-1)**((J+1)*j));
 if(phases!==expected)throw Error("phase filter");
 if(!(J%2)&&!(j%2)&&c(2*j)!==c(j))throw Error("doubled profile");
 checks++;
}
let max=[0,0], M=1024, grid=4096;
for(let k=0;k<grid;k++){
 const x=2*Math.PI*k/grid;
 let v=0;for(let j=1;j<M;j++)v+=c(2*j)*Math.sin(j*x)/(2*j**4);
 v*=4*Math.sqrt(3)/(9*Math.PI);
 if(v>max[0])max=[v,x];
}
console.log({checks,oddGridPeak:max[0],evenGridPeak:max[0]/16,phase:max[1]});
```
