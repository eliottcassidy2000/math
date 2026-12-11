# Ordinary Collatz root law: collision dimension above 0.9999999

This sharpens [Ramanujan's mod-9 sidecar](ramanujan_collatz_ordinary_clock_ternary_collision_dimension_20261211.md) for the **stationary predecessor-weighted unit law**, not for uniform positive integer trajectories. Use the same a=(sqrt(21)−3)/2, b=1−a, D(x)=x/2, O(x)=(3x+1)/2. If X,Y are independent roots from the law, then

    Pr[X=Y mod 3^h] ≪ ((1.000000040)^2 / 3)^h.

The lower collision dimension is at least 1−2log₃(1.000000040), strictly greater than 0.9999999 by log(1+x)<x and log(3)>1. This supplies a bound at **all** h from one finite verified inequality, not an extrapolation of numerical collisions. It does not establish dimension one, absolute continuity, a finite-clock cutoff, or Collatz convergence.

## Retain a vector of conditional norms

For h≥k let f_h be the stationary density on units mod 3^h for normalized counting measure. In the notation of the preceding result, f_h=K_h E_h f_(h−1), with K_h=b(1−aU_h)^(-1) and E_h the O-push multiplying the source density by 3 on its image. For each unit r mod 3^k let z_h(r)=||1_(x=r mod 3^k) f_h||₂ on the **full** level h probability space.

Put Q=3^(k−1), M=3^k. On a target coarse class x=O(r) for r a unit modulo Q, the O-push's norm is exactly

    sqrt(3) · sqrt(z_(h−1)(r)^2 + z_(h−1)(r+Q)^2 + z_(h−1)(r+2Q)^2)

for h≥k+1. Other classes have norm zero. The factor is sqrt(3) because O multiplies the density by 3 and thins counting measure by 1/3. The three inputs are disjoint, so this step is a Euclidean sum, not a triangle inequality. Summing all rotated O-pushes by Minkowski on each individual output class gives z_h≤F_k(z_(h−1)) coordinatewise. To evaluate F_k, walk the D-cycle on units mod M; at each x update

    u(x)=a u(previous x)+sqrt(3)b sqrt(sum of the three parent entries squared),

with source zero when there is no parent. Solve this linear cyclic recurrence after the source norms are fixed. F_k is positive, monotone and homogeneous. Thus any positive vector v with F_k(v)≤lambda v implies z_h≪lambda^h v and ||f_h||₂²≪lambda^(2h), with constants depending only on the fixed k and v. Dividing by 2·3^(h−1) gives the collision bound. This uses all coarse classes but never supposes their tails independent.

## Integer certificate at k=12

The following replay finds a trial vector by floating arithmetic and then verifies the whole inequality with integers. It checks the exact rational upper bounds for a and sqrt(3)b algebraically, and checks every rounded source by squaring. To be rigorous around the wrap, start the upper cyclic recurrence from a uniform supersolution. Its first ending value is no larger than the initial value. Run a second circuit from that ending value; monotonicity makes that end no larger than the second start. That second circuit is therefore a periodic supersolution, so it dominates the exact F_k. Finally check the prescribed rational lambda entry by entry. No floating value is used as an unchecked upper bound. At k=12 this checks 354,294 coordinates and certifies lambda=1.000000040; the observed upper ratio before the final comparison is about 1.00000003484.

```js
const k=12,M=3**k,Q=M/3,D=(M+1)/2,L=2*Q;
const den=10n**15n,AA=791287847477921n,AL=791287847477919n,SQ=1732050807568878n,BB=361500052325312n;
const poly=x=>x*x+3n*x*den-3n*den*den;
if(poly(AL)>=0n||poly(AA)<=0n||SQ*SQ<=3n*den*den||BB*den<SQ*(den-AL))throw Error('coefficient guards');
const a=(Math.sqrt(21)-3)/2,b=Math.sqrt(3)*(1-a),cyc=new Uint32Array(L),par=new Int32Array(M);par.fill(-1);
for(let x=1,i=0;i<L;i++,x=(x*D)%M)cyc[i]=x;
for(let r=1;r<Q;r++)if(r%3)par[(3*r+1)*D%M]=r;
let z=new Float64Array(M);for(const x of cyc)z[x]=1;
const q=new Float64Array(M),out=new Float64Array(M);
let hi=0,lo=0,rounds=0;
for(let t=0;t<400;t++){
 let c=0;for(const x of cyc){const r=par[x];q[x]=r<0?0:b*Math.sqrt(z[r]*z[r]+z[r+Q]*z[r+Q]+z[r+2*Q]*z[r+2*Q]);c=a*c+q[x];}
 // Q is so large that a^L underflows; use the computed cyclic seed.
 hi=0;lo=Infinity;
 for(const x of cyc){c=a*c+q[x];out[x]=c;hi=Math.max(hi,c/z[x]);lo=Math.min(lo,c/z[x]);}
 for(const x of cyc)z[x]=out[x]/hi;
 rounds=t+1;if(hi/lo<1+1e-13)break;
}
const v=new BigUint64Array(M);for(const x of cyc){v[x]=BigInt(Math.round(1e12*z[x]));if(v[x]===0n)throw Error('empty vector');}
const source=new BigUint64Array(M);let top=0n;
for(const x of cyc){const r=par[x];if(r<0)continue;
 const a=v[r],b=v[r+Q],c=v[r+2*Q];
 const s=BigInt(Math.ceil(Number(BB)/Number(den)*Math.hypot(Number(a),Number(b),Number(c))))+2n;
 if(s*s*den*den<BB*BB*(a*a+b*b+c*c))throw Error('source bound');
 source[x]=s;if(s>top)top=s;
}
const ceil=(a,b)=>(a+b-1n)/b;
const start=ceil(top*den,den-AA);
let c=start;
for(const x of cyc)c=ceil(AA*c,den)+source[x];
if(c>start)throw Error('starting bound');
const end=c,lambdaDen=1000000000n,lambda=1000000040n;
let max=0;
for(const x of cyc){c=ceil(AA*c,den)+source[x];if(c*lambdaDen>lambda*v[x])throw Error('subeigen at '+x+' '+Number(c)/Number(v[x]));max=Math.max(max,Number(c)/Number(v[x]));}
if(c>end)throw Error('cyclic bound');
console.log({k,rounds,lo,hi,max,verified:Number(lambda)/Number(lambdaDen)});

```

The exploratory ratios decrease with k. Their convergence to one is not justified by this finite certificate or by ordinary stationarity alone.


## Every cylinder, not just average collisions

For supremum norms in each coarse class, replace the Euclidean source sum by the maximum of the three source entries and replace sqrt(3) by 3. Exactly the same monotone cyclic supersolution argument now gives ||f_h||∞≪(1.000180)^h, using the 1,062,882 unit classes modulo 3^13. Thus uniformly over all addresses r,

    ν(r mod 3^h) ≪ (1.000180/3)^h ≪ 3^(−0.9998 h).

This is a uniform Frostman inequality, not an almost-every-address statement. The verification below yields a maximum tested ratio about 1.00016633719 before applying the strict rational envelope. It still does not give a uniform bound on ||f_h||∞ itself.

With lambda_2=1.000000040 and lambda_infty=1.000180, interpolation gives lower Rényi dimension at least 1−2 log₃(lambda_2) for 1<p≤2, and
1−[2 log₃(lambda_2)+(p−2) log₃(lambda_infty)]/(p−1) for p≥2. This follows from ||f||₁=1, the L² certificate and the supremum certificate; no independent five-norm estimates are assumed.

## Refining the sidecar cannot worsen the growth rate

For any fixed p≥1 (including infinity), take the p-norm on fibers when projecting sidecar vectors from level k+1 to k; call this projection Q. The source embedding commutes exactly with Q: the nine subcells aggregate as two successive triples. The positive resolvent satisfies QK_(k+1)≤K_k Q by the triangle inequality on fibers, because rotation permutes the fibers. Therefore QF_(k+1)≤F_k Q. Iterating shows that the optimal exponential norm-growth upper estimate in this hierarchy cannot increase with k. This does not prove that its limit is one.

```js
const k=13,M=3**k,Q=M/3,D=(M+1)/2,L=2*Q;
const den=10n**15n,AA=791287847477921n,AL=791287847477919n,BB=626136457566243n;
const poly=x=>x*x+3n*x*den-3n*den*den;
if(poly(AL)>=0n||poly(AA)<=0n||BB<3n*(den-AL))throw Error('coefficient guards');
const a=(Math.sqrt(21)-3)/2,b=3*(1-a),cyc=new Uint32Array(L),par=new Int32Array(M);par.fill(-1);
for(let x=1,i=0;i<L;i++,x=(x*D)%M)cyc[i]=x;
for(let r=1;r<Q;r++)if(r%3)par[(3*r+1)*D%M]=r;
let z=new Float64Array(M);for(const x of cyc)z[x]=1;
const q=new Float64Array(M),out=new Float64Array(M);
let hi=0,lo=0,rounds=0;
for(let t=0;t<400;t++){
 let c=0;for(const x of cyc){const r=par[x];q[x]=r<0?0:b*Math.max(z[r],z[r+Q],z[r+2*Q]);c=a*c+q[x];}
 // Q is so large that a^L underflows; use the computed cyclic seed.
 hi=0;lo=Infinity;
 for(const x of cyc){c=a*c+q[x];out[x]=c;hi=Math.max(hi,c/z[x]);lo=Math.min(lo,c/z[x]);}
 for(const x of cyc)z[x]=out[x]/hi;
 rounds=t+1;if(hi/lo<1+1e-13)break;
}
const v=new BigUint64Array(M);for(const x of cyc){v[x]=BigInt(Math.round(1e12*z[x]));if(v[x]===0n)throw Error('empty vector');}
const source=new BigUint64Array(M);let top=0n;
for(const x of cyc){const r=par[x];if(r<0)continue;
 const a=v[r],b=v[r+Q],c=v[r+2*Q];
 const max=(a>b?(a>c?a:c):(b>c?b:c));
 const s=(BB*max+den-1n)/den;
 source[x]=s;if(s>top)top=s;
}
const ceil=(a,b)=>(a+b-1n)/b;
const start=ceil(top*den,den-AA);
let c=start;
for(const x of cyc)c=ceil(AA*c,den)+source[x];
if(c>start)throw Error('starting bound');
const end=c,lambdaDen=1000000000n,lambda=1000180000n;
let max=0;
for(const x of cyc){c=ceil(AA*c,den)+source[x];if(c*lambdaDen>lambda*v[x])throw Error('subeigen at '+x+' '+Number(c)/Number(v[x]));max=Math.max(max,Number(c)/Number(v[x]));}
if(c>end)throw Error('cyclic bound');
console.log({k,rounds,lo,hi,max,verified:Number(lambda)/Number(lambdaDen)});

```
