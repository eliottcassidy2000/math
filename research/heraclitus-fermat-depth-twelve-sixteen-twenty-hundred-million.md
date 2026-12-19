# Hundred-million trace cutoff at Fermat depths 12, 16 and 20

The [previous hundred-million run](https://github.com/eliottcassidy2000/math/blob/260f342751dc47f9592af082512f58b40d9b11fd/research/heraclitus-fermat-first-two-depth-layers-trace-hundred-million.md) covers d=4 and d=8. At the next three marked layers, complementary factors must also have q>100,000,000: d=12,16 for n≥9 and d=20 for n≥10. The earlier cutoff was ten million at those layers. This is an exclusion on Fermat-specific balanced traces, not a factorization method or a proof that every later rung is composite.

The variables are those of the preceding note: B=2^(2^(n−2)−d/4), q=(a+b)/B for factors 1+aB and 1+bB, and X=(b−a)/2. The necessary square relation is
```
X² = (q²−4·2^d) z_n + q,   z_n=2^(2^(n−1)−d/2−2).
```
The admissible trace is 1 mod 8 and exceeds 2^(d/2+1). The [square-trace exclusion](https://github.com/eliottcassidy2000/math/blob/df984656bd4151e4952c9199d5ea9164b584806d/research/heraclitus-fermat-quarter-depth-nonsquare-trace-cone.md) applies from the stated starting rungs, where r≥6d+4. Under the one-prime masks 527, 536 and 493 nonsquare traces survive, respectively. Every one fails each early rung separately and hits incompatible phases on two of the late periodic prime tests. For the latter, multiplying z at n=16 by the recurrence factor gives 2^32768, which has odd order at all tested primes, so its successive squarings are periodic from the first position.

For a factor ratio R≥1 the earlier identity gives q+2/B²=√(2^d+B^−4)(√R+1/√R). Thus the respective ratios exceed (1,500,000)², (380,000)², and (97,000)². These are necessary restrictions inside three selected layers only.

## Replay
```js
const P=[];
for(let p=3;p<=50000;p+=2){
 let k=3;while(k*k<=p&&p%k)k+=2;if(k*k>p)P.push(p);
}
function pow(a,n,p){let y=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)y=y*a%p;return y;}
function gcd(a,b){return b?gcd(b,a%b):a}
let stats=[];for(const [d,n0,expected] of [[12,9],[16,9],[20,10]]){
 const c=2**(d/2+2), K=2**(d+2);
 function orb(p,n,N){
  const a=[], seen=new Set();let z=pow(2,2**(n-1)-d/2-2,p);
  while(!seen.has(z)&&a.length<=N){seen.add(z);a.push(z);z=c*z*z%p;}
  return a.length<=N?a:null;
 }
 const R=P.flatMap(p=>{
  const a=orb(p,n0,80);if(!a)return [];
  const b=new Uint8Array(p),f=new Uint8Array(p);
  for(let i=0;i<p;i++)b[i*i%p]=1;
  for(let i=0;i<p;i++){const w=(i*i-K+p*K)%p;f[i]=a.some(z=>b[(w*z+i)%p])?1:0;}
  return [[p,b,f]];
 });
 
 function hit(q,p,b,z){const i=q%p;return b[((i*i-K+p*K)%p*z+i)%p];}
 const lo=R.filter(([p])=>p<=20000), C=lo.map(([p,b])=>[p,b,orb(p,16,p)]);
 let count=0,survivors=[];
 for(let q=2**(d/2+1)+1;q<=100000000;q+=8){
  if(!R.every(([p,,f])=>f[q%p]))continue;
  if(Math.floor(Math.sqrt(q))**2===q)continue;
  count++;
  for(let n=n0;n<16;n++)if(!lo.some(([p,b])=>!hit(q,p,b,pow(2,2**(n-1)-d/2-2,p))))
   throw Error("early rung");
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
if(JSON.stringify(stats)!==JSON.stringify([{d:12,n0:9,count:527,survivors:[],bank:1033},{d:16,n0:9,count:536,survivors:[],bank:1033},{d:20,n0:10,count:493,survivors:[],bank:1033}]))throw Error("census");

```
