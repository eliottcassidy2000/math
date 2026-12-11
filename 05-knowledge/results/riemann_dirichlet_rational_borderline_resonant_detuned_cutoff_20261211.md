# A uniform rational-borderline formula for the three-height angular support

2026-12-11. For the three-height detuning model of the [cutoff calculation](https://github.com/eliottcassidy2000/math/commit/90820fdc7b876039c77ddb72acf58cab0a4ba4bb) and the [fast-angle estimate](https://github.com/eliottcassidy2000/math/commit/cabbf9dc41ee4629d9af1690fb8290f2b0b93d91), use the following explicit rate-one radial convention. Set
     
    F_w(θ,β)=|w_1 exp(iθ)+w_2 exp(−iβ)+w_3 exp(−iθ)|,
    C(Ω,d)=max_(α,β) min_(w≥0,Σw=1) ∫_0^∞ e^(−s) F_w(α+Ωs,β+ds) ds.

This is a deterministic angular support value, not a rare-tail probability. The frequency convention makes detuning BΩ−Ad enter without a factor two.

Let A→∞, B be fixed, gcd(A,B)=1, d∼γ A³ with γ>0, and let Δ=BΩ−Ad stay bounded. Take w₀=(1/3,1/3,1/3), F=F_(w₀), and write c_(j,k) for its normalized two-torus Fourier coefficients. Define C∞=c_(0,0), and let κ be the maximum of the real slow primitive
     
    V(β)=Σ_(k≠0) c_(0,k) exp(ikβ)/(−ik).

Put K=4√3/(9π), R_B(ψ)=−K Σ_(j≥1) cos(2πBj/3)cos(jψ)/j³, and P_η f(ψ)=∫_0^∞ e^(−s) f(ψ+ηs) ds. For `A,B both odd` define M_(A,B)(Δ)=max P_Δ R_B. For opposite parity define M_(A,B)(Δ)=(1/8)max P_(2Δ) R_B. Then, uniformly on bounded Δ,
     
    C(Ω,d) = C∞ + κ/d + A^(−3) M_(A,B)(Δ) + o(A^(−3)).

This combines the rational resonance block and its bounded mistuning with a uniform control of *all nonresonant modes*, including passage through the weight minimum. If a separate deterministic prime-support approximation is uniform to o(A^−3), the same angular term transfers by that approximation; no such prime error is assumed here.

## Cone coefficients and the rational line

Near each of the four zeros of F, the local linearized norm in coordinates u=θ−θ₀,v=β−β₀ is sqrt(u²/3+v²/9). The zeros are (±2π/3,0) and (±π/3,π). The Fourier transform of the planar norm |x| away from the zero frequency is −2π|ξ|^(−3): use Δ|x|=1/|x| and the Gaussian integral representation of 1/|x|. The two linear scale factors and the torus normalization give −√3/(18π|k|³) per conical phase factor when |k|→∞ with j fixed. After a smooth localization, the quadratic error has derivative bounds O(r^(2−l)) at distance r from a zero; splitting into r≤1/|ξ| and dyadic annuli outside, with five integrations by parts on the outer pieces, gives O(|ξ|^−4). The same argument on the first-order norm gives a uniform global O((1+|j|+|k|)^−3) coefficient bound.

The resonant indices are (Bj,−Aj). Their four phase factors sum to
     
    2 cos(2πBj/3)[1+(−1)^((A+B)j)].

Indeed the two pairs contribute 2cos(2πBj/3) and 2(−1)^(Aj)cos(πBj/3), and the two cosines differ by (−1)^(Bj). Each resonant frequency sees the radial divisor 1−ijΔ. Pairing its conjugate and using dominated cubic decay gives, after multiplication by A³, P_Δ R_B(ψ) when both integers are odd, with ψ=Bα−Aβ. Otherwise only even j survive. Since cos(4πBj/3)=cos(2πBj/3), the even subseries is exactly R_B(2ψ)/8 before smoothing, giving the stated halved phase scale and eighth-sized amplitude after smoothing.

At Δ=0, if 3∤B the peak is at 0 and is 16√3 ζ(3)/(81π): the derivative sign follows by twice differentiating the cosine series in the Abel sense, giving a negative multiple of log(2|cos ψ+1/2|), and using that the derivative vanishes at 0 and π. If 3|B the peak shifts to π and equals √3 ζ(3)/(3π). In that case the derivative on (0,π) is a positive multiple of Σ sin(jψ)/j², which increases and then decreases to zero there because its derivative is −log(2 sin(ψ/2)). Both constants are divided by eight at opposite parity. The peak decreases strictly with |Δ|: for 0<a<b the exponential smoothing operators satisfy P_b=(a/b)P_a+(1−a/b)P_b P_a, and averaging a nonconstant circle function by the strictly positive wrapped kernel lowers its maximum. The same conclusion from a=0 follows by strict averaging.

## Nonresonant control

For j=0 the nonconstant modes give V(β)/d+O(d^−2) uniformly. For j≠0 and |k|≤A|j|/(2B), the radial divisor has magnitude at least a constant times d A|j|, giving total O_B(1/(dA)) by summing the cubic Fourier bound. In the complementary k range split at |j|=d/(2(1+|Δ|)). For smaller j and Aj+Bk nonzero the divisor has magnitude at least d|Aj+Bk|/(2B). Summing over the near-resonant k with |k| comparable to A|j| gives O_B(log(2A|j|)/(d(A|j|)^3)) for that j, by the harmonic sum over nonzero Aj+Bk. Farther k give O_B(1/(d(A|j|)^3)). For larger j in this complementary k range, simply bound the sum of cubic Fourier weights by O_B(1/(A²d)). This proves a uniform nonresonant error O_B(A^−4) in the stated scaling. The slow phase β and the resonant phase ψ can be chosen independently by choosing α after β.

## Why optimizing the weights does not remove the term

For w near w₀ the four zeros remain uniformly nondegenerate cones. The previous cubic coefficient bound and nonresonant error are therefore uniform near w₀. A derivative in w is bounded with l angular derivatives costing O(r^−l) near its zeros, so the same localization gives Fourier decay of order two for weight derivatives. Consequently the change in the slow plus exact resonant contribution between w and w₀ is O_B((d^−1+A^−2)||w−w₀||).

The full-torus mean of F_w is minimized uniquely at w₀ by permutation symmetry and convexity, with a strictly quadratic lower bound there. For the latter, integrate on small fixed neighborhoods where the phasor is bounded away from zero: tangent directions that change one weight are transverse to the phasor near configurations with one phasor at i and the other two aligned at 1. Those neighborhoods give a positive definite Hessian on the zero-sum weight tangent space, and uniqueness follows from convexity. Uniform convergence of the radial averages to the full-torus means for all w follows by finite Fourier approximation of this compact equicontinuous family: any fixed nonzero mode has diverging radial frequency. Thus all minimizing weights lie near w₀, uniformly in α,β, for large A.

Completing the square against the O_B(A^−2||w−w₀||) perturbation and the uniform O_B(A^−4) nonresonant error shows that minimizing at fixed phases can reduce the equal-weight value by only O_B(A^−4). The independent maximization of β and ψ then proves the formula.

## Finite check at B=1

The replay tests the smoothing/parity identity at sampled phases and mistunings, and gives the odd and even zero-mistuning peak values numerically. The proof controls the nonresonant term independently of this truncated series check.

```js
const coeff=k=>-4*Math.sqrt(3)/(9*Math.PI)*Math.cos(2*Math.PI*k/3)/k**3;
function smooth(phase,eta,parity,M){
 let s=0;
 for(let k=1;k<=M;k++){
  if(parity==="even"&&k%2)continue;
  const x=k*phase,a=k*eta;
  s+=coeff(k)*(Math.cos(x)-a*Math.sin(x))/(1+a*a);
 }
 return s;
}
let checks=0;
for(const eta of [0,.1,1,3])for(let i=0;i<32;i++){
 const x=i/17;
 if(Math.abs(smooth(x,eta,"even",4000)-smooth(2*x,2*eta,"odd",2000)/8)>1e-13)throw Error("even sublattice");
 checks++;
}
console.log({checks,oddPeak:smooth(0,0,"odd",4000),evenPeak:smooth(0,0,"even",4000)});
```
