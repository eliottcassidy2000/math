# Two-added-runner degree-nine certificate when the fast speeds share gcd ≥107

A continuation of the [one-replacement all-height theorem](https://github.com/eliottcassidy2000/math/commit/4e174df4d5ea36ab327810b7823efff9e6d9e86f).

**Theorem.** Delete any two speeds from either 13-runner founder A={1,...,13}, B={1,...,11,13,24}. Insert arbitrary distinct positive integers v,w, neither already retained. If gcd(v,w)≥107, a positive danger-count polynomial certificate of degree at most 9 exists at lambda=1/14. No upper bound on either inserted speed is required. Not an unrestricted LRC result.

## Joint fast register, not independence

Write v=ga,w=gb, coprime a,b, a≠b, g=gcd(v,w). Let I_m(t)=1_{||mt||<1/14}. Their joint mean c=integral I_v I_w depends only on a,b. Fourier coefficients of the unit tooth I_1 are sin(pi k/7)/(pi k) for k≠0 and 1/7 for k=0. Parseval on matched frequencies and the elementary Bernoulli polynomial series give
```
c = 1/49 + [B2({(a-b)/14})-B2({(a+b)/14})]/(ab)
  = [4ab+(r-7)^2-(s-7)^2]/(196ab),
r = (a-b) mod14, s=(a+b) mod14, B2(t)=t^2-t+1/6.
```
Exactly 1/91 ≤ c ≤ 1/14 for distinct coprime a,b. Equality at a,b=1,13 and 1,2 respectively. Indeed B2 has range length 1/4, so ab≥27 satisfies both bounds; check the finite remaining pairs with ab≤26 by the rational formula. Thus even arbitrarily fast teeth can have a joint law far from the product 1/49. The three masses of I_v+I_w are 1-2/7+c, 2/7-2c, c.

Let d(t) be the eleven-speed retained danger count. Expand any candidate polynomial P:
```
P(d+I_v+I_w)=P(d)+Delta P(d)(I_v+I_w)+Delta^2 P(d) I_v I_w.
```
Define L(c)=integral [(1-2/7+c)P(d)+(2/7-2c)P(d+1)+c P(d+2)]. This is affine in c, so its minimum occurs at one of the two sharp endpoint laws. At c=1/91 and 1/14 their mass numerators are (66,24,1)/91 and (11,2,1)/14.

The one-tooth primitive bound is 3/(49v) and 3/(49w). Since a,b distinct, 1/v+1/w≤3/(2g). The centered primitive of I_v I_w-c is periodic with period 1/g and oscillation at most c(1-c)/g (total positive variation over one period). Choosing its center yields absolute bound c(1-c)/(2g)≤13/(392g). The centered constant does not change the integration-by-parts bound since d and the primitive agree at the period endpoints t=0,1. Therefore for TV1=TV(Delta P(d)), TV2=TV(Delta^2 P(d)),
```
E P(D) >= min(L(1/91),L(1/14)) - (36 TV1+13 TV2)/(392g).
```
This is a correlated two-clock certificate, not an independence estimate. It parallels preserving a shared initial ternary branch in the [suffix-gcd branch law](https://github.com/eliottcassidy2000/each-problem/commit/e1f8e789126974df348ec8e0e89c51da81538d2d).

## Exact eleven-speed base sweep

There are 144 distinct eleven-speed retained bases from both founders. Enumerate the 70 degree-nine polynomials with root 1 and four pairs of consecutive roots. For every base at least one polynomial gives positive L at both endpoints. Minimize the floor of the bound on g over these polynomials. Largest cutoff is 106, attained on {1,2,3,4,5,7,9,10,11,13,24}, roots 1,2,3,4,5,9,10,11,12. Hence g≥107 suffices for every base. The second largest cutoff is 105, next 98. Unlike the one-speed result, we have NOT covered every small-gcd pair: the near-frequency case gcd=1 may have a long slow envelope not captured by the period argument.

## Replay (JavaScript, exact integer arithmetic)
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let a=1;a<=26;a++)for(let b=a+1;a*b<=26;b++)if(gcd(a,b)===1){
 const r=((a-b)%14+14)%14,s=(a+b)%14,num=4*a*b+(r-7)**2-(s-7)**2,den=196*a*b;
 if(91*num<den||14*num>den)throw Error('joint bound');
}
const P=[];
for(let a=2;a<=12;a++)for(let b=a+2;b<=12;b++)for(let c=b+2;c<=12;c++)for(let d=c+2;d<=12;d++){
 let R=[1,a,a+1,b,b+1,c,c+1,d,d+1];P.push({R,z:Array.from({length:14},(_,i)=>R.reduce((p,r)=>p*BigInt(r-i),1n))});
}
const seeds=[Array.from({length:13},(_,i)=>i+1),[1,2,3,4,5,6,7,8,9,10,11,13,24]];
let seen=new Set(),outs=[];
for(let seed of seeds)for(let i=0;i<13;i++)for(let j=i+1;j<13;j++){
 let B=seed.filter((_,k)=>k!==i&&k!==j),key=B.join();if(seen.has(key))continue;seen.add(key);
 let Q=B.reduce((p,x)=>p*(14*x)/gcd(p,14*x),1),q=BigInt(Q),ev=new Map([[0,0],[Q,0]]);
 for(let v of B)for(let k=0;k<v;k++)for(let [r,delta] of [[1,-1],[13,1]]){
  let t=(14*k+r)*(Q/(14*v));ev.set(t,(ev.get(t)||0)+delta);
 }
 let x=0,D=11,I=[],p=Array(12).fill(0n);
 for(let [t,delta] of [...ev].sort((a,b)=>a[0]-b[0])){if(t>x){I.push(D);p[D]+=BigInt(t-x)}x=t;D+=delta}
 let best=null;
 for(let {R,z} of P){
  let l1=p.reduce((s,m,i)=>s+m*(66n*z[i]+24n*z[i+1]+z[i+2]),0n),l2=p.reduce((s,m,i)=>s+m*(11n*z[i]+2n*z[i+1]+z[i+2]),0n);
  if(l1<=0n||l2<=0n)continue;
  let a=z.map((v,i)=>i<13?z[i+1]-v:0n),b=a.map((v,i)=>i<12?a[i+1]-v:0n),t1=0n,t2=0n;
  for(let k=1;k<I.length;k++){let n=I[k],m=I[k-1],u=a[n]-a[m],v=b[n]-b[m];t1+=u<0n?-u:u;t2+=v<0n?-v:v;}
  let M=36n*t1+13n*t2,c1=q*M*91n/(392n*l1),c2=q*M*14n/(392n*l2),c=c1>c2?c1:c2;
  if(!best||c<best.c)best={R,c};
 }
 if(!best)throw Error('no certificate');
 outs.push({B,cutoff:Number(best.c),R:best.R});
}
outs.sort((a,b)=>b.cutoff-a.cutoff);console.log(outs.length,outs.slice(0,3));
```
