# Two-term asymptotics and strict interpolation for the unmarked wheel profile

This works on the [Poisson-weighted Gaussian critical profile](https://github.com/eliottcassidy2000/abstract-structures/blob/e2464b11d46dc3d56f66b2d767bbac5074a208d9/abstract-concepts/gilbreath-wheel-dyadic-endpoint/unmarked-survivor-count-threshold.md) and sharpens its [leading tail laws](https://github.com/eliottcassidy2000/abstract-structures/blob/63cbe28adc9f0ebe3102c0e16069de4500cf224e/abstract-concepts/gilbreath-wheel-dyadic-endpoint/unmarked-poisson-profile-tail-laws.md). Throughout phi is the standard Gaussian density, Pi_lambda is the homogeneous Poisson process of intensity lambda on the line, W_lambda=lambda^(-1) sum phi(t) over its points, and F(lambda)=E|W_lambda−1|/2. These are asymptotics of the *limiting profile*, not finite-rank error estimates for the model or statements about actual primes.

## Sparse side: Gaussian tail mass is the next term

For L=log(1/lambda) and t=sqrt(2L−log(2pi)) (so phi(t)=lambda), we have
```
 1−F(lambda)
 = 1−exp(−2 lambda t) + exp(−2 lambda t)·2 upperPhi(t)
   + O(upperPhi(t)^2)
 = 2 lambda sqrt(2L)
   + 2 lambda [1−(log(2pi))/2]/sqrt(2L)
   + O(lambda L^(−3/2)).
```
Indeed 1−F=E min(1,W_lambda). An occupied central interval contributes exactly one to this truncated quantity. On the event that the interval is empty, the outside process is independent and every outside jump is between zero and one. For those jumps w_i,
```
 sum w_i − sum_(i<j) w_i w_j ≤ min(1,sum w_i) ≤ sum w_i.
```
This follows from the first two inclusion-exclusion terms for a union of independent events of probabilities w_i, then by limits for countably many jumps. The outside expected total mass is 2 upperPhi(t), and the expected pair product sum is half its square by the second Poisson factorial moment. This proves the first estimate; the second follows by Gaussian integration by parts, upperPhi(t)=phi(t)(t^(-1)+O(t^(-3))), and expansion of t.

## Dense side: the first correction is negative

Put mu_j=integral phi^j=(2pi)^((1−j)/2)/sqrt(j). Then
```
 F(lambda) = [1/(2 pi^(3/4) sqrt(lambda))]
   · [1 + (2/(3 sqrt(pi)) − 1/sqrt(2pi))/(24 lambda)
        + O(lambda^(−2))].
```
For the computation standardize X=(sum phi−lambda)/sqrt(lambda mu_2), and let psi(s)=E exp(isX). Put a_j=mu_j/mu_2^(j/2). Poisson exponent expansion gives, on 0≤s≤lambda^(1/16),
```
 Re psi(s)=exp(−s²/2) [
   1 + (a_4 s^4/24 − a_3² s^6/72)/lambda
   + O((s^6+s^8+s^12)/lambda²)].
```
Indeed the real part of the exponent after the quartic has remainder O(s^6/lambda²); the imaginary part is −a_3 s³/(6 sqrt(lambda))+O(s^5/lambda^(3/2)), and its cosine gives the squared cubic term. All bounds are integrable after division by s². On lambda^(1/16)<s≤u_0 sqrt(lambda mu_2) for fixed small u_0, use 1−cos(u phi)≥c u² phi² to get Gaussian decay. For s≥u_0 sqrt(lambda mu_2), the integral of 1−cos(u phi(t)) over 1≤t≤2 is uniformly positive for u≥u_0: phi is strictly monotone with derivative bounded away from zero there, and integration by parts bounds the cosine integral by O(1/u); on the intervening compact interval strict positivity and continuity suffice. Thus |psi|≤exp(−c lambda) on this last range, where the s^(-2) weight is integrable.

Apply E|X|=(2/pi) integral_0^infinity (1−Re psi(s))/s² ds, which follows from the scalar identity for |x| by integrating the nonnegative integrand. The two integrals for the correction are the Gaussian half moments of s² and s⁴ in ratio 1:3. Relative to the leading E|X|=sqrt(2/pi), this gives (a_3²−a_4)/(24 lambda). Substitution yields the displayed negative coefficient.

## Strict order

The original thinning gives decreasing convex order for W_lambda. It gives **strict** monotonicity of F as well. For lambda_2>lambda_1 condition on the dense point set and thin with probability lambda_1/lambda_2. The normalized thinned sum has mean W_(lambda_2). Conditionally its law can fall below one: omit the finitely many points in an interval whose remaining tail mass is below lambda_1. On a dense-set event of positive probability, its total unnormalized mass is above lambda_1, so including a suitable finite group also makes the thinned sum exceed one with positive probability. Conditional Jensen for |x−1| is strict on that event. Thus the profile interpolates strictly rather than developing plateaus.

## Numerical diagnostic

The following six quadratures check the dense coefficient, using the characteristic function directly. The proofs above, not the quadratures, establish the error orders.
```js
const mu2=1/(2*Math.sqrt(Math.PI));
const phi=x=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI);
const want=(2/(3*Math.sqrt(Math.PI))-1/Math.sqrt(2*Math.PI))/24;
const sim=(f,a,b,n)=>{let h=(b-a)/n,s=f(a)+f(b);for(let i=1;i<n;i++)s+=(i%2?4:2)*f(a+i*h);return s*h/3};
for(const l of [8,16,32,64,128,256]){
 const f=t=>{if(!t)return 0;const A=t/Math.sqrt(l*mu2);
  const re=2*l*sim(x=>-2*Math.sin((A*phi(x))/2)**2,0,9,600);
  const im=2*l*sim(x=>Math.sin(A*phi(x))-A*phi(x),0,9,600);
  return (Math.exp(-t*t/2)-Math.exp(re)*Math.cos(im))/(t*t);
 };
 const val=l*Math.sqrt(2/Math.PI)*sim(f,0,14,800);
 console.log(l,val,want);
 if(l>=64&&Math.abs(val-want)>1e-4)throw Error("coefficient");
}
```
