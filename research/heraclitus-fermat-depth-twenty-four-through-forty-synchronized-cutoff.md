# A synchronized 100-million trace sieve at Fermat depths 24 through 40

This extends the [first deeper three layers](https://github.com/eliottcassidy2000/math/blob/cda347e0a89300caaa13a9aa2a1b4d538d11fc56/research/heraclitus-fermat-depth-twelve-sixteen-twenty-hundred-million.md) to d=24,28,32,36,40. For each of these layers and every rung n≥10, the trace q of any complementary pair must exceed 100,000,000. This is an all-rung-in-range finite trace exclusion for specific depths, not an assertion that any such complementary pair exists or a proof of Fermat compositeness.

Let M=2^n, r=M/4−d/4, B=2^r, and D=1+aB, E=1+bB. For q=(a+b)/B and X=(b−a)/2 the necessary equation is
```
X² = (q² − 4·2^d) z_n + q,  z_n = 2^(2^(n−1)−d/2−2).
```
Here q≡1 mod 8 and q>2^(d/2+1). The [square-trace result](https://github.com/eliottcassidy2000/math/blob/df984656bd4151e4952c9199d5ea9164b584806d/research/heraclitus-fermat-quarter-depth-nonsquare-trace-cone.md) applies since r≥6d+4 already at n=10, including r=246 at d=40. Individual prime masks leave 490, 504, 491, 452 and 493 nonsquare traces, respectively. Their late phase sets do not synchronize: a pair of marked primes has disjoint allowed residue classes modulo the gcd of its two periods for each candidate. Rungs 10–15 are checked individually. For late rungs the orbit of c z_n, with c=2^(d/2+2), is successive squaring starting from 2^32768; all tested primes are below 50,000, so the order of this element is odd and the orbit is periodic from the outset. The replay works with z_n directly via z↦c z², and rejects nothing via a truncated orbit unless the orbit fully repeats within its specified budget.

The exact trace/ratio relation q+2/B²=√(2^d+B^−4)(√(E/D)+1/√(E/D)) yields respective strict lower bounds on E/D of 24,000², 6,100², 1,500², 380² and 94².

## Exact integer replay

Products are reduced before combining with the recurrence factor. This is important in JavaScript at depth 40, where an unreduced three-factor product can exceed the safe-integer bound. Subtractions are also normalized before multiplication; all intermediary integers in the displayed code are safely below 2^53.

```js
const P=[];
for(let p=3;p<=50000;p+=2){
 let k=3;while(k*k<=p&&p%k)k+=2;if(k*k>p)P.push(p);
}
function pow(a,n,p){let y=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)y=y*a%p;return y;}
function gcd(a,b){return b?gcd(b,a%b):a}
let stats=[];for(const [d,n0,expected] of [[24,10],[28,10],[32,10],[36,10],[40,10]]){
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
 for(let q=2**(d/2+1)+1;q<=100000000;q+=8){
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

if(JSON.stringify(stats)!=="[{\"d\":24,\"n0\":10,\"count\":490,\"survivors\":[],\"bank\":1033},{\"d\":28,\"n0\":10,\"count\":504,\"survivors\":[],\"bank\":1033},{\"d\":32,\"n0\":10,\"count\":491,\"survivors\":[],\"bank\":1033},{\"d\":36,\"n0\":10,\"count\":452,\"survivors\":[],\"bank\":1033},{\"d\":40,\"n0\":10,\"count\":493,\"survivors\":[],\"bank\":1033}]")throw Error("trace census");
```
