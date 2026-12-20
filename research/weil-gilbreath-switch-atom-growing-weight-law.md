# How much of the switch atom is needed when the weight exponent grows?

[Hadamard's half-atom law](https://github.com/eliottcassidy2000/math/blob/7dfbc946ab0e509cf1bcb053e9f72cb1afe5650c/research/hadamard-gilbreath-switch-mid-atom-weight.md) gives the cancellation fraction at fixed weight exponent p. [Lagrange's growing-weight law](https://github.com/eliottcassidy2000/math/blob/0e05b7a1684480452c1287d935b43891898b0df9/research/lagrange-gilbreath-tangent-reflection-all-orders.md) concerns the earlier smooth zero. At the actual switch there is a different, explicitly measurable quantity.

Put n=k+1/2 and p=λn+γ, with λ in a compact subset of (0,∞) and bounded γ. Let t be the fraction of the atom included at the switch that makes the raw signed tail zero. With the usual lane skew η=sΔ'''(s)/(3Δ''(s)),

    T(λ) = 1/λ − 1/(exp(λ)−1),
    t = T(λ) + [B(λ)+γ T'(λ)]/n + O(n^−2),
    B(λ) = [1−(λ/2)coth(λ/2)] [(1+3η)/λ² + 1/(4 sinh²(λ/2))].

The first correction at γ=0 is strictly negative for any η≥−1/3, in particular for the Gaussian lane. The limit T decreases from 1/2 to 0: T'(λ)=−1/λ²+1/(4sinh²(λ/2))<0. Thus in this regime the atom share is not a perturbation of one half.

## Smooth and atomic pieces in a common switch frame

Use cell units and measure distance x from the actual switch D_*/s=n+C/n+O(n^−3). Divide the raw smooth decline and subsequent atoms by the current switch jump before weighting, and scale the weight to 1 at that switch. The j-th later switch is at x=j+O((j+1)/n²). Its normalized atom mass is 1−j/n+O((j+1)²/n²), since the unweighted jump is a constant times reciprocal midpoint with only even relative corrections. The smooth density on x between later switches j and j+1 is

    1 + [−j−1/2 + 3η(x−j−1/2)]/n + O((x+1)²/n²).

In fact the active count there is n+j+1/2. The curvature magnitude in cell units is proportional to −Δ''(s(1+(x−j−1/2)/(n+j+1/2)+O(n^−2)))/(n+j+1/2). This gives the displayed density. Replacing the moving interval boundaries by integers changes only the second-order remainder.

The normalized weight is e^(−λx)[1+(λx²/2−γx)/n+O((1+x)^4/n²)] in the Taylor range x≤n^(1/8). The omitted tail is exponentially small uniformly for compact positive λ: up to x=n use (1+x/(D_*/s))^−p≤e^(−c x); beyond n retain the exact power and bound the cell densities by O(n/(n+x)). The leading smooth integral is 1/λ and the leading sum of later atoms is 1/(exp(λ)−1); subtract, since the initial included atom must offset the raw open tail. The γ term differentiates their difference.

At γ=0 the order-1/n correction is the integral of e^(−λx)[λx²/2−floor(x)−1/2+3η({x}−1/2)] minus the sum of e^(−λj)(λj²/2−j) over j≥1. Using ∫ e^(−λx)floor(x) dx = 1/[λ(exp(λ)−1)] and the two geometric moments yields B above. As λ→0 the separate coefficients obey T=1/2−λ/12+O(λ³) and B→−1/6−η/4, agreeing with the large-p part of the fixed-p formula. This check is not a uniform small-λ error estimate.

Archive comparisons: [the earlier skew calculation](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md) retains the within-cell coordinate, [the marked residual atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/12fb17877f63b34a69734ed326ead61d5afc6584/abstract-concepts/gilbreath-weighted-curvature-tail-first-zero.md) distinguishes boundary slope from total mass, and the [two-block residue control](https://github.com/eliottcassidy2000/math/blob/88bfe59713be9db3a2cebd1234043ab6991a6180/research/hadamard-gilbreath-asymmetric-markov-two-block-seam-law.md) is a different example of preserving a marked seam before summation. This is an analytic model calculation, not a prime bound.

## Quadratic-lane numerical check

```js
function measure(k,L){
 const n=k+.5,p=n*L;
 const S=j=>j+Math.sqrt(j)/(Math.sqrt(j)+Math.sqrt(j+1));
 const D=S(k),J=D*(1/k-1/(k+1)),w=x=>Math.exp(-p*Math.log1p((x-D)/D));
 let b=0,a=0;
 for(let j=k;j<k+100;j++){
  // Quadratic kernel: smooth curvature magnitude is 2/(j+1).
  b+=2/(j+1)* D/(p-1)*(w(S(j))*(S(j)/D)-w(S(j+1))*(S(j+1)/D));
  const x=S(j+1);a+=2*x*(1/(j+1)-1/(j+2))*w(x);
 }
 return (b-a)/(2*J);
}
for(const L of [0.5,2,4]){
 const lim=1/L-1/Math.expm1(L),B=(1-L/(2*Math.tanh(L/2)))*(1/(L*L)+1/(4*Math.sinh(L/2)**2));
 console.log({L,lim,B,checks:[50,100,200,400].map(k=>(k+.5)*(measure(k,L)-lim))});
}
```
