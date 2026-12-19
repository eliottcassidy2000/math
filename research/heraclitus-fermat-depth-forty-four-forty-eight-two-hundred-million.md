# Synchronized Fermat traces through two hundred million at depths 44 and 48

This extends the [hundred-million bound through depth 40](https://github.com/eliottcassidy2000/math/blob/21f1662366e027abce78877c9b0d88fff3463821/research/heraclitus-fermat-depth-twenty-four-through-forty-synchronized-cutoff.md). For either depth 44 or 48, at every rung n≥11, any compatible complementary pair has trace q>200,000,000. The independent 1,033-prime masks leave 862 and 758 nonsquare candidates respectively. No one survives the synchronized phase test.

The coordinates are r=2^(n−2)−d/4, B=2^r, q=(a+b)/B for the factor marks 1+aB,1+bB. The necessary squared relation is (⁠(b−a)/2⁠)²=(q²−4·2^d)z_n+q, with z_n=2^(2^(n−1)−d/2−2). The admissible trace is 1 mod 8 and exceeds 2^(d/2+1). The [square-trace criterion](https://github.com/eliottcassidy2000/math/blob/df984656bd4151e4952c9199d5ea9164b584806d/research/heraclitus-fermat-quarter-depth-nonsquare-trace-cone.md) applies because r≥6d+4 at n=11 for both layers. For n=11,…,15 test each rung directly. At n≥16 put c=2^(d/2+2); cz_n starts at 2^32768 and squares at every step, so is periodic from n=16 for every odd prime in the bank. The test pairs phase sets with disjoint images modulo the gcd of their periods; it never intersects phases by treating different prime choices as independent indices.

The exact ratio relation from the earlier note gives E/D>46² and >10² respectively, since √(2^d+B^−4)≤2^(d/2)+1 and 1/√(E/D)≤1. These are additional selected layers, not an all-index compositeness theorem or a general factorization claim.

## Replay

Every recurrence multiplication below is reduced before incorporating the coefficient; the largest unreduced number is bounded well within the exact integer range of JavaScript.

```js
const P=[];
for(let p=3;p<=50000;p+=2){
 let k=3;while(k*k<=p&&p%k)k+=2;if(k*k>p)P.push(p);
}
function pow(a,n,p){let y=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)y=y*a%p;return y;}
function gcd(a,b){return b?gcd(b,a%b):a}
let stats=[];for(const [d,n0,expected] of [[44,11],[48,11]]){
 const c=2**(d/2+2), K=2**(d+2);
 function orb(p,n,N){
  const a=[], seen=new Set();let z=pow(2,2**(n-1)-d/2-2,p);
  while(!seen.has(z)&&a.length<=N){seen.add(z);a.push(z);z=(c%p)*(z*z%p)%p;}
  return a.length<=N?a:null;
 }
 const R=P.flatMap(p=>{
  const a=orb(p,n0,80);if(!a)return [];
  const b=new Uint8Array(p),f=new Uint8Array(p);
  for(let i=0;i<p;i++)b[i*i%p]=1;
  for(let i=0;i<p;i++){const w=((i*i-K)%p+p)%p;f[i]=a.some(z=>b[(w*z+i)%p])?1:0;}
  return [[p,b,f]];
 });
 
 function hit(q,p,b,z){const i=q%p;return b[(((i*i-K)%p+p)%p*z+i)%p];}
 const lo=R.filter(([p])=>p<=20000), C=lo.map(([p,b])=>[p,b,orb(p,16,p)]);
 let count=0,survivors=[];
 for(let q=2**(d/2+1)+1;q<=200000000;q+=8){
  if(!R.every(([p,,f])=>f[q%p]))continue;
  if(Math.floor(Math.sqrt(q))**2===q)continue;
  count++;
  for(let n=n0;n<16;n++)if(!lo.some(([p,b])=>!hit(q,p,b,pow(2,2**(n-1)-d/2-2,p))))
   survivors.push(["early",q,n]);
  const S=C.map(([p,b,a])=>[p,a.length,a.flatMap((z,i)=>hit(q,p,b,z)?[i]:[])]);
  let conflict=false;
  for(let i=0;i<S.length&&!conflict;i++)for(let j=i+1;j<S.length&&!conflict;j++){
   const [,u,U]=S[i],[,v,V]=S[j],g=gcd(u,v);
   if(U.every(x=>V.every(y=>(x-y)%g)))conflict=true;
  }
  if(!conflict){survivors.push(q);}
 }
 stats.push({d,n0,count,survivors,bank:R.length});
}

if(JSON.stringify(stats)!=="[{\"d\":44,\"n0\":11,\"count\":862,\"survivors\":[],\"bank\":1033},{\"d\":48,\"n0\":11,\"count\":758,\"survivors\":[],\"bank\":1033}]")throw Error("trace census");
```
