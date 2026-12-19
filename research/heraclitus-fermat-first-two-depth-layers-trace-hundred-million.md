# Hundred-million trace cutoff on the first two Fermat depth layers

The earlier [first-layer synchronization](https://github.com/eliottcassidy2000/math/blob/6739c653bfbf6f44428ab7a87335e518b378254f/research/heraclitus-fermat-quarter-layer-joint-phase-sieve-2500000.md) and [deeper layer pass](https://github.com/eliottcassidy2000/math/blob/761e86e4ca3b885c4804735926329380896d547e/research/heraclitus-fermat-depth-eight-twelve-sixteen-synchronous-ten-million.md) left numerical cutoffs. Here is a checkable extension at the two first layers, using prime-wise residue tables but retaining the same ruler for the final phase comparisons.

**Result.** On d=4 at every n≥7 and d=8 at every n≥8, the trace q of a complementary factor pair of 2^(2^n)+1 must exceed 100,000,000. The corresponding factor ratios exceed 24,000,000² and 6,000,000², respectively. The d=4 layer at n=7 is therefore entirely empty by the earlier signed-descent cap. This last conclusion concerns one special layer at an already known rung, not whether any new Fermat number is composite.

## Arithmetic reduction

Write r=2^(n−2)−d/4, B=2^r, and the two factors as 1+aB,1+bB. Then q=(a+b)/B is odd, X=(b−a)/2 satisfies
```
X²=(q²−4·2^d) z_n+q,   z_n=2^(2^(n−1)−d/2−2).
```
In the claimed range, q≡1 mod 8 and q>2^(d/2+1). Square q is impossible by the [signed-depth square cone](https://github.com/eliottcassidy2000/math/blob/df984656bd4151e4952c9199d5ea9164b584806d/research/heraclitus-fermat-quarter-depth-nonsquare-trace-cone.md); its bound r≥6d+4 holds from the indicated rungs. The recurrence is z_(n+1)=2^(d/2+2) z_n². Independently permitting every phase at each of 1,033 primes leaves 804 and 580 nonsquare traces, respectively. Initial rungs use individual exact nonsquare reads. All remaining candidates, starting at rung 16, have a two-prime incompatible-phase certificate. For example q=17,250,025 at d=4 and q=20,529,265 at d=8 both need a common phase at 3 and 18,433, which does not exist.

The ratio transfer follows from `q+2/B² = sqrt(2^d+B^(−4))(sqrt(R)+1/sqrt(R))`. At n=7,d=4 the [signed descent](https://github.com/eliottcassidy2000/math/blob/134d1ae0cf6f30bc79015545b73640848dbfa566/research/heraclitus-fermat-quarter-depth-signed-linear-descent.md) gives q<1+2^(4(2+√16.5))<1+2^25 on a<B, and q<2·16 on a≥B. Both contradict the new lower bound. For general larger rungs neither inequality excludes an entire layer.

## Standalone exact replay

All arithmetic below is integral and stays within JavaScript's exact integer range. Taking complete short orbits in the one-prime sieve includes their transient states. In the last check, multiplying the orbit at n=16 by 2^(d/2+2) gives 2^32768, which has odd order at the checked primes; all those cycles start with no transient. Two passing phases can coexist only if they agree modulo the gcd of the periods.
```js
const P=[];
for(let p=3;p<=50000;p+=2){
 let k=3;while(k*k<=p&&p%k)k+=2;if(k*k>p)P.push(p);
}
function pow(a,n,p){let y=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)y=y*a%p;return y;}
function gcd(a,b){return b?gcd(b,a%b):a}
for(const [d,n0,expected] of [[4,7,804],[8,8,580]]){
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
 if(R.length!==1033)throw Error("prime bank");
 function hit(q,p,b,z){const i=q%p;return b[((i*i-K+p*K)%p*z+i)%p];}
 const lo=R.filter(([p])=>p<=20000), C=lo.map(([p,b])=>[p,b,orb(p,16,p)]);
 let count=0;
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
  if(!conflict)throw Error("late rung");
 }
 if(count!==expected)throw Error("surviving trace count");
}
```
This bounded parameter certificate does not address the unbounded nonsquare branch.
