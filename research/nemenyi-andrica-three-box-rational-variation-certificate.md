# Rational three-box variation certificate improves the spectral gate

The prior [analytic bound](https://github.com/eliottcassidy2000/math/commit/badf1d0a94aeb11952c07f4a90ec6760f444ed25) V<1.491 for F=sinc³ can be sharpened with fully integer arithmetic to V<1.389. Consequently the [finite-band theorem](https://github.com/eliottcassidy2000/math/commit/8efd5fc7ec00ab8dcb476cb2ffe470983322e7ac) remains valid with 0.118 in place of 0.11 in |S_Y(T)|≤CT, for √Y/(50 log Y)≤T≤40√(Y log Y), RH, p≥2^64. This is still a conditional theorem with an unproved cancellation premise.

## Replay and error analysis

Put g=t|F'|=3 sin²(t)|t cos(t)−sin(t)|/t³. Midpoint mesh h=1/4096 on [0,1024]. The rational recurrence below uses B=2^80 and represents sine and cosine using integer pairs scaled by B; Taylor initialization at half-step and full-step has error at most 9/B each coordinate (eight terms truncated, and the Taylor remainder smaller than 1/B). The update multiplies by the approximate rotation and truncates each coordinate toward zero. Its operator error is <13/B and truncation vector length <2/B. Thus over N=4194304 steps the Euclidean error is bounded by (13+15N)/B·exp(13N/B)<10^−16. This bounds both coordinate errors.

For sine/cosine arguments of magnitude at most 2, the sum of the absolute Lipschitz constants of g as a function of those coordinates is at most 36/t²+36/t³. The weighted aggregate evaluation error is therefore ≤36·10^−16 (6/h+10/h²)<10^−6, using midpoint sums Σ(i+1/2)^−2≤6, Σ(i+1/2)^−3≤10. The code rounds each positive approximate g contribution upward by one integer unit.

The quadrature error is at most (h/2)∫|g'|. On [0,1], F is the characteristic function of three independent Uniform[−1,1] variables, with total variance one; |F'|,|F''|≤1, giving ∫|g'|≤1.5. On [1,∞), direct differentiation gives |g'|≤9/t²+21/t³+15/t⁴ almost everywhere (absolute-value cusps harmless), whose integral is 24.5. Thus quadrature error ≤26/8192. Tail from 1024 is bounded using t|F'|≤3/t²+3/t³, integral 3/1024+1.5/1024².

```js
let B=1n<<80n,D=8192n,N=4194304;
function sc(num,den){
  let s=0n,c=0n,fn=1n;
  for(let k=0;k<=15;k++){
    if(k)fn*=BigInt(k);
    let z=B*num**BigInt(k)/(den**BigInt(k)*fn);
    if(k%4===0)c+=z;if(k%4===1)s+=z;
    if(k%4===2)c-=z;if(k%4===3)s-=z;
  }return [s,c]
}
let [s,c]=sc(1n,D),[S,C]=sc(2n,D),sum=0n,BB=B*B,DD=D*D;
for(let i=0;i<N;i++){
  let j=BigInt(2*i+1),x=j*c-D*s;if(x<0)x=-x;
  sum+=3n*s*s*x*DD/(BB*j*j*j)+1n;
  [s,c]=[(s*C+c*S)/B,(c*C-s*S)/B]
}
if(sum!==6842885981813271303866937688n)throw Error("replay");
if(1000000n*sum>=1381910n*B*4096n)throw Error("bound");
```

The exact upper-rounded midpoint sum divided by B·4096 is <1.381910. Adding 10^−6, quadrature and tail yields <1.388016<1.389. For the enlarged coefficient C=.118 the middle integral costs 6CV/(a√Y)<.9835. The same band endpoint charges scale by .118/.11 so are <.00021. Other charges unchanged: .004+.00646+.002. Total <.99617. All constants overlap the verified finite prefix, but none prove the extra phase premise.

Connections: the prior MRB signed-sine Gaussian remainder (derivative tariff), arithmetic tensor geometry's exact integer replay, and the Sierpiński finite-prefix guard. This is a rigorously improved three-child Fourier certificate; the peer fourth-moment route is mathematically separate.
