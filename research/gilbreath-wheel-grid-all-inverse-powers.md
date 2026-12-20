# Every inverse-power term of the signed wheel grid debt

[Euler's ζ(3) calculation](https://github.com/eliottcassidy2000/math/blob/dfa9afa71d5009abe654a60b92df1c8105b9e730/research/euler-gilbreath-wheel-grid-zeta3-correction.md) exposed the first trivial zero in the grid law. The same endpoint split determines **all fixed orders**. For E(d)=Σ_(1≤j<d)F(j/d)−d(ζ(2)−1), with the same offset filter F, the asymptotic expansion is

    E(d) ∼ −log² d + 2 log d + B
           + [d − π cot(π/d) + π²/(6d)]
           − Σ_(k≥1) (2+B_(2k)/k) ζ(2k+1) d^(−2k),

where B is the constant of the [log-grid calculation](https://github.com/eliottcassidy2000/math/blob/f91d32263f9e0d792a40b05ccfef6214cece9d7f/research/gilbreath-wheel-grid-exact-log-debt-and-mixed-finite-differences.md), and B_(2k) are Bernoulli numbers. The bracket is the convergent sum of all **odd** inverse powers for d>1; the last series is an asymptotic series, not asserted convergent. In particular the coefficients of d⁻³ and d⁻⁴ are 2ζ(4) and −119ζ(5)/60. There are no additional logarithms at any positive inverse power.

## Even inverse powers: exactly the endpoint logarithms

At the left endpoint, the real part of the filter is −log t−A(t), where

    A(t)=log(2π)+log(sin(πt)/(πt))+cos(2πt).

This is even analytic near zero. Its coefficient at t^(2k) is

    a_k = −ζ(2k)/k + (−1)^k(2π)^(2k)/(2k)!,  k≥1.

The Euler product for sine supplies the first term. The singular part of F at each endpoint is log² t+2A(t) log t (using inward distance t at that endpoint). A cutoff term t^s has grid discrepancy ζ(−s)d^(−s) apart from smooth endpoint corrections. Its s-derivative at s=2k gives −ζ′(−2k)d^(−2k), because ζ(−2k)=0. With both ends, the coefficient is −4 a_k ζ′(−2k); the zeta functional equation and Euler's Bernoulli formula simplify it to −(2+B_(2k)/k)ζ(2k+1).

To justify the cutoff rule to any desired order, choose a smooth χ equal to one near zero and supported short of the other endpoint. The Mellin transform of χ(t)t^s is −(s+v)^(-1) times the Mellin integral of χ′ against t^(s+v). Away from its simple pole v=−s this decays faster than any power vertically, uniformly for s in a small disk around a specified nonnegative even integer. Mellin summation against ζ(v) d^v and shifting a fixed distance left gives the integral pole at v=1 and the singular-lattice pole at v=−s. Polynomial vertical bounds for ζ in fixed strips suffice. Cauchy differentiation makes the error uniform in s. Subtract sufficiently many such local singular terms at both ends before applying ordinary Euler–Maclaurin to the remaining function. Thus truncation gives an asymptotic through every fixed order; the leading log² and log terms are the s=0 part already computed.

## Odd inverse powers: the analytic odd germ

The squared real part apart from its logs is even. The imaginary part is π/2−(πt+sin 2πt), whose square has only one odd germ:

    −π(πt+sin 2πt).

Under reflection, the odd endpoint derivatives have opposite signs. Their Euler–Maclaurin terms are therefore 2ζ(2k)d^(−2k+1) for the sine, plus π²/(6d) from the linear term. The cotangent sum d−π cot(π/d) is exactly Σ_(k≥1) 2ζ(2k)d^(−2k+1). This explains the two parity ladders: odd powers are analytic boundary derivatives; even powers are logarithmic boundary defects evaluated at trivial zeros.

The original mark h=1 affects **both** ladders, not merely the leading logarithm. The coefficients can be inserted in the same tilted-divisor expectations or their mixed finite differences without reselecting prime coordinates. This is finer control of wheel energy, not a statement about the adjacency of primes.

## Numerical check

After removing the odd terms through d⁻⁵, the extracted coefficient of d⁻⁴ is −2.05706 at d=64 and −2.05670 at d=128, approaching −119ζ(5)/60≈−2.05657.

```js
console.log((()=>{const Z=[0,0,Math.PI**2/6,1.2020569031595942854,Math.PI**4/90,1.0369277551433699263,Math.PI**6/945,1.0083492773819228268,Math.PI**8/9450],ber=[0,1/6,-1/30,1/42,-1/30],B=2*(-2.00635645590858485)+Math.log(2*Math.PI)**2-1-Math.PI**2/4;
function E(n){let sum=0,c=0;for(let j=1;j<n;j++){let t=j/n,x=-Math.log(2*Math.sin(Math.PI*t))-Math.cos(2*Math.PI*t),y=Math.PI/2-Math.PI*t-Math.sin(2*Math.PI*t);let z=x*x+y*y-c,u=sum+z;c=(u-sum)-z;sum=u;}return sum-n*(Z[2]-1);}
return [5,8,16,32,64,128,256].map(d=>{let l=Math.log(d),o=Math.PI**2/(6*d);for(let k=1;k<4;k++)o+=2*Z[2*k]/d**(2*k-1);let y=E(d)+l*l-2*l-B-o;return [d,y*d*d,(y+(2+ber[1])*Z[3]/d**2)*d**4];});})());
```
