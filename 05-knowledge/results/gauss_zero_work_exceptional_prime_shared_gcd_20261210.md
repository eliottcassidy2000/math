# The shared divisor after a rare square-root-scale prime

[Euler's marked large-prime crossover](https://app.slack.com/archives/C0CR5PHT4LR/p1796942412495579) and [the two local forgetting laws](https://app.slack.com/archives/C0CR5PHT4LR/p1796942426509119) describe the residual board after removing the large prime. Keep instead the **gcd of the two remaining legs**. Its tail is inverse-square, rather than the inverse-linear tail of [the unconditioned zero-work gcd](https://app.slack.com/archives/C0CR5PHT4LR/p1796942372626429).

Fix B and λ≥max(1,√(B/2),√(2/B)), let the board bound go to infinity, and condition on the marked prime >λ√q and which leg it occupies. Let K be its short cofactor and L the other leg, and take D=gcd(K,L) after deleting the marked prime. Then D has a limiting positive-integer law. Write rail G for the prime on the g-leg and rail B for the prime on the denominator leg. For every integer d,

    Pr(d | D) = d^(-3) ∏_{p|d} c_p,
    c_p = p/(p+1)          on rail G,
    c_p = p²/(p²+p+1)      on rail B.

In the limiting laws, as x→∞,

    Pr_G(D>x) ~ 1/(2ζ(2)x²),
    Pr_B(D>x) ~ [∏_p (1 − (p+2)/(p(p²+p+1)))]/(2x²).

The mean of the limiting law is finite on both rails, equal to ∏_p(1+c_p/[p(p+1)]); on G this is ∏_p(1+1/(p+1)²). Its second moment is infinite. These statements take the limit of the board sample first, then the tail of the resulting D law; no finite-board moment convergence is assumed.

## Derivation and what both rails share

For a fixed prime p, write u=p^-2, v=p^-1. On G the short cofactor valuation is ordinary geometric with parameter u, and the other leg is geometric with parameter v tilted by 1−1/p on nonzero values. On B the short cofactor is the u-geometric tilted by that same factor, and the other leg is ordinary v-geometric. These are the cofactor and long-leg laws in the marked crossover; the fixed-prime valuations in the two legs factor, with independence across primes. Tilting a geometric r in this way changes its positive threshold tail to ((1−1/p)/(1−r/p)) r^j for j≥1. Taking the minimum immediately gives c_p p^-3j. Tightness of the whole gcd follows from D≤K and the tight limiting short-cofactor law in the marked crossover; consequently the finite-prime calculation really does specify the limiting integer law without a large-prime-square sieve.

There is a further rail-independent readout. Conditional on v_p(D)=j≥1, the exponent left in KL/D² has pgf

    [(1−u)(1−v)/(1−uv)] · [1/(1−u z)+1/(1−v z)−1].

Once both exponents are known positive through j digits, the tilts cancel by geometric memorylessness. The two residual exponents have the ordinary respective parameters and the event that the minimum is exactly j forces at least one residual exponent zero. The quoted pgf counts these two axes minus their common origin. This agreement is for shared primes; when v_p(D)=0 the two tilted rails need not agree.

## Tail and moments

Write C_0=∏_p(1−c_p p^-3). Taking local differences gives P(D=d)=C_0 d^-3 f(d), with f multiplicative, f(1)=1 and f(p^e)=c_p(1−p^-3)/(1−c_p p^-3) for e≥1. Since f(p)−1=O(1/p) and f*μ has no higher prime-power coefficients, its absolute divisor coefficients divided by their divisors are summable. Averaging the divisor expansion gives mean ∏_p(1+(f(p)−1)/p). Multiplying by C_0 and simplifying, the local factors are 1−(1−c_p)/p−c_p/p³. On G these reduce exactly to 1−p^-2; on B they are the product displayed above. Partial summation of this mean against d^-3 gives the claimed factor 1/(2x²).

For the mean use D=Σ_(d|D) φ(d): the local geometric sum contributes c_p/(p(p+1)), proving convergence and the formula. The second moment diverges by the inverse-square tail; equivalently the positive-real moment transform has a pole at order two with residue twice the displayed tail coefficient.

## Local replay

The following numerically sums the two valuation laws for ten primes and checks the divisor tail, mean and first conditional residual coefficient.

```js
function check(p,rail){
 const u=p**-2,v=p**-1;
 const tilt=(r,e)=> (1-r)/(1-r/p)*(e===0?1:(1-1/p)*r**e);
 const geom=(r,e)=>(1-r)*r**e;
 const A=e=>rail===0?geom(u,e):tilt(u,e), B=e=>rail===0?tilt(v,e):geom(v,e);
 const c=rail===0?p/(p+1):p*p/(p*p+p+1);
 let f=0,mean=0;
 for(let a=0;a<60;a++)for(let b=0;b<60;b++){
  const q=A(a)*B(b),d=Math.min(a,b);f+=q;mean+=q*p**d;
 }
 if(Math.abs(f-1)>1e-12||Math.abs(mean-(1+c/(p*(p+1))))>1e-12)throw [p,rail,f,mean];
 for(let d=1;d<=4;d++){
  let tot=0,first=0;
  for(let a=d;a<60;a++)for(let b=d;b<60;b++){
    const q=A(a)*B(b);tot+=q;
    if(Math.min(a,b)===d&&a+b===2*d+1)first+=q;
  }
  if(Math.abs(tot/(c*p**(-3*d))-1)>1e-12)throw [p,rail,d,tot];
  const want=(u+v)*(1-u)*(1-v)/(1-u*v);
  if(Math.abs(first/(tot*(1-u*v))-want)>1e-12)throw [p,rail,d,first,want];
 }
 return 1;
}
let q=0;for(const p of [2,3,5,7,11,13,17,19,23,29])for(const rail of [0,1])q+=check(p,rail);
console.log({q});
```
