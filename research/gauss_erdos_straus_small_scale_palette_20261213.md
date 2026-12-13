# A four-scale Type II palette below ten million

In the [Paley rectangle construction](https://github.com/eliottcassidy2000/math/commit/0665ed1b4b0c8729ea87737ff163bcfb59b313c3), allow a scale h:
```
p=4huv−(u+v)/t; denominators (huv, phtu, phtv).
```
Every odd prime p≤10,000,000 has a solution in this chart with h in **{1,2,3,5}**. Exactly three of those primes fail the two-scale palette {1,2}. Their least scales and one witness each are:
```
p       h     u    v     t
3361    5     5    34    1
7681    5     2   197    1
31081   3     1  2595   44
```
These statements concern the particular unnormalized scale h, not the least common divisor of actual denominators, the least distance above p/4, or a classification of all Type II solutions.

## Fast rectangle replay

For fixed p,h and u≤v, write d=4huv−p. The condition d|(u+v) implies
```
p+4hu² = d(4hut−1).
```
Thus each row of the lattice scan uses factors f≡−1 mod 4hu of p+4hu². It is enough to try integers u with `u²(4h−2)≤p`, because `u+v≤2uv` and t≥1. Conversely any positive such f gives d and t, and the congruence implies `v=(p+d)/(4hu)` is integral. The only additional check is v≥u. Consequently exhaustive failed scans at smaller h certify the least scales in the table.

The first pass uses prime Paley contacts q≤10,000 to mark 658,587 primes with h=1. The remaining 5,991 are tested by factoring the row inventories using a smallest-prime-factor array; 5,831 further primes work at h=1, 157 first work at 2, one at 3, two at 5. The replay independently cross-multiplies every accepted solution in the original equation. It checks 664,578 odd primes and does not imply the four-scale palette covers any later interval.

```js
"use strict";
const N=10000000,Q=10000;
const prime=new Uint8Array(N+1).fill(1);prime[0]=prime[1]=0;
for(let i=2;i*i<=N;i++)if(prime[i])for(let j=i*i;j<=N;j+=i)prime[j]=0;
function inv(a,q){let s=1,t=0,b=q;while(b){const k=Math.floor(a/b);[a,b]=[b,a-k*b];[s,t]=[t,s-k*t]}if(a!==1)throw Error("not invertible");return (s%q+q)%q}
function divisors(n){let out=[];for(let t=1;t*t<=n;t++)if(n%t===0)out.push(t,...(t*t===n?[]:[n/t]));return out}
function run(){
 const mark=new Uint16Array(N+1),witness=new Uint16Array(N+1);
 const cuts=[19,97,499,1999,5003,10000], reports={};let idx=0, found=0,contacts=0;
 const total=prime.reduce((s,t)=>s+t,0)-1;
 for(let q=3;q<=Q;q++){
  while(idx<cuts.length&&cuts[idx]<q){reports[cuts[idx++]]=found}
  if(q%4!==3||!prime[q])continue;
  const H=(q+1)/4,R=new Set();
  for(const t of divisors(H)){
   const r=q-inv((4*t*t)%q,q);
   if(R.has(r))throw Error("collision");R.add(r);contacts++;
   let leg=1; // Euler criterion below also checks the Paley shore.
   let a=r,b=(q-1)/2;while(b){if(b&1)leg=leg*a%q;a=a*a%q;b>>=1}
   if(leg!==q-1)throw Error("wrong shore");
   for(let p=r;p<=N;p+=q)if(p>=3&&prime[p]&&!mark[p]){
    mark[p]=q;witness[p]=t;found++;
   }
  }
 }
 while(idx<cuts.length)reports[cuts[idx++]]=found;
 let missed=[],largestQ=0,hard=[];
 for(let p=3;p<=N;p++)if(prime[p]){
  if(!mark[p]){missed.push(p);continue}
  const q=mark[p],t=witness[p],u=(q+1)/(4*t),b=(4*t*t*p+1)/q,v=(b+1)/(4*t),x=u*v,y=p*t*u,z=p*t*v;
  if(!Number.isInteger(v)||!Number.isInteger(u)||x>=p||x<=0)throw Error("bad solution");
  const P=BigInt(p),X=BigInt(u)*BigInt(v),Y=P*BigInt(t)*BigInt(u),Z=P*BigInt(t)*BigInt(v);
  if(4n*X*Y*Z!==P*(X*Y+Y*Z+X*Z))throw Error("Egyptian identity");
  if(q>largestQ){largestQ=q;hard=[p,t]} 
 }
 return {total,found,contacts,reports,missed,largestQ,hard};
}
const R=run();
const spf=new Uint16Array(3*N+1);
for(let i=2;i*i<spf.length;i++)if(!spf[i])for(let j=i*i;j<spf.length;j+=i)if(!spf[j])spf[j]=i;
function hFast(p,h){
 for(let u=1;u*u*(4*h-2)<=p;u++){
   let mod=4*h*u,P=p+mod*u,r=P,div=[1];
   while(r>1){const q=spf[r]||r;let e=1,l=div.length;while(r%q===0){r/=q;e*=q;for(let i=0;i<l;i++)div.push(e*div[i]);}}
   for(const f of div)if(f%mod===mod-1){const d=P/f,v=(p+d)/mod,t=(f+1)/mod;if(v>=u)return [u,v,t];}
 }
 return null;
}
const cnt=[0,0,0,0,0,0,0], recent=[],hard=[];
for(const p of R.missed){
 let done=false;for(let h=1;h<=6;h++){const a=hFast(p,h);if(a){const [u,v,t]=a.map(BigInt),P=BigInt(p),H=BigInt(h),x=H*u*v,y=H*P*t*u,z=H*P*t*v;if(4n*x*y*z!==P*(x*y+x*z+y*z)||x>=P)throw Error('bad second-stage solution');cnt[h]++;if(h>=3)hard.push([p,h,...a]);done=true;break}}
 if(!done)recent.push(p);
}
console.log({N,found:R.found,miss:R.missed.length,cnt,hard,recent});
```
