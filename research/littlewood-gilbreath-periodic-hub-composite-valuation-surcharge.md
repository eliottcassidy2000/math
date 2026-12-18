# Small-prime factors change the periodic hub surcharge

In the [prime-period proof](https://github.com/eliottcassidy2000/math/blob/bc0af7b25b06e3f7e9c8e2e31472ef97bfb56ab7/research/littlewood-gilbreath-periodic-hub-exact-dilation-price.md), the extra dilation rate for a repeating block of q returns was exactly C/(q−1) at sufficiently large prime q. For composite periods the replacement is not automatically C/φ(q).

Fix a nonempty set P of prime divisors of q and make the prime-power factors of q sufficiently large (for fixed P). Then the exact optimum is

    κ_q = κ + C_P / (φ(qM)/φ(M)),    M=10010.

The rational slope set, grouped offsets, and constant C_P are all finite and independent of the exponents. Here are the coefficients before dividing by the number φ(qM)/φ(M) of unit lifts per base class:

| P | All 108 words | Fixed words 0 and 107 |
|---|---:|---:|
| {2} | 2.16528662 | 9.66906863 |
| {3} | 1.36467457 | 6.82497963 |
| {5} | 1.64414237 | 9.14441580 |
| {17} | 1.92181833 | 8.83571632 |
| {19} | 1.58520151 | 8.73189886 |
| {3,17} | 2.51708392 | 7.81366806 |
| {727} or {1151} | 1.62090059 | 8.94897131 |

For dyadic periods the denominator is q, not q/2, because the base class has already fixed the parity. For ternary periods it is 2q/3. The {3,17} constant cannot be obtained by adding the separate corrections: a pair of optional marks must lock in both components to share a physical letter. These statements concern admissible endpoint tuples, not actual runs of primes.

## Exact lifting law

Use the mandatory-gap and chamber notation of the prime-period proof. Put A=a mod M, b_o=A o mod M, and s_p=v_p(M), k_p=v_p(q). The correct slot-lock condition without any coprimality assumption on q and M is

    qM divides a(o−o')−(b_o−b_o').

The M-congruence is automatic. For a pair let τ=(b_o−b_o')/(o−o') be its reduced rational slope. A unit a can lock it only if τ is a p-adic unit and τ≡A mod p^s_p for every p in P, once k_p is large. These slope neighborhoods belonging to distinct rationals are disjoint in every p-component at large precision, because all nonzero rational differences are fixed.

For one such τ and each p, truncate the distance to τ by recording j_p=max(0,k_p+s_p−v_p(a−τ)). For each exact tail j_p>0 there are φ(p^j_p) lifts, while j_p=0 has one lift. Only j_p≤max_{o≠o'} v_p(o−o') can lock a pair. Across components the same τ must hold, not a different rational slope at each p. Thus a lift with L=∏ p^j_p groups optional endpoints by the key

    (denominator(τ) b_o−numerator(τ) o, o mod L),

and is represented φ(L) times. If L≥M no two distinct optional offsets can lock, so it suffices to enumerate L<M. For each (A,τ,L), compute g as the largest interval whose interior can be avoided by a single letter for each group. Its contribution to C_P is φ(L) M(1/g−1/d(A))/2880. One only needs slopes from pairs lying inside any one selected widest mandatory gap; if none of those pairs locks, the gap already achieves d(A). These grouping keys can also be read as the valuation refinement of the [affine slot collision](https://github.com/eliottcassidy2000/abstract-structures/blob/0836272f18e4f386c047f561c01663037778a6dc/abstract-concepts/gilbreath-hub-affine-guard-collision-nonmirror-census.md): the slope identifies the potential shared register, the local precision decides whether it is actually shared.

The chamber-translation argument did not use primality of q. Every a is a unit modulo q, so the q translates of any chosen optimal gap still have bounded intersection degree on the q word slots. A single large block simultaneously attains all chamber optima. The [prime number theorem in fixed arithmetic progressions](https://personal.math.ubc.ca/~andrewr/pubs/EBPAP.pdf) then gives the rate for that block, at run length going to infinity first.

## Replay

Use the 108 divided physical words W as in the prime-period replay. Here M is squarefree, so the code's base compatibility test uses gcd(M,p).

```js
function calc(W,P){
 const M=10010,gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
 const O=W[0].filter(o=>W.every(w=>w.includes(o)));
 const U=[...new Set(W.flat())].filter(o=>!O.includes(o));
 const count=U.map(o=>W.reduce((m,w,i)=>w.includes(o)?m:m|(1n<<BigInt(i)),0n)),full=(1n<<BigInt(W.length))-1n;
 let stats=[],basket=new Map(),Lset=[[1,1]];
 for(const p of P){const old=Lset.slice();for(const [L,w] of old)for(let t=p;L*t<M;t*=p)Lset.push([L*t,w*(t-t/p)]);}
 for(let a=1;a<M;a++) if(gcd(a,M)===1){
 const B=O.map(o=>o===M?M:a*o%M).sort((x,y)=>x-y);
 const b=U.map(o=>a*o%M);
 const gaps=B.slice(1).map((p,i)=>({lo:B[i],hi:p,pts:[]}));
 for(let i=0;i<U.length;i++)gaps.find(g=>g.lo<b[i]&&b[i]<g.hi).pts.push(i);
 for(const g of gaps)g.pts.sort((i,j)=>b[i]-b[j]);
 gaps.sort((a,b)=>(b.hi-b.lo)-(a.hi-a.lo));
 const G=gaps[0],d=G.hi-G.lo,R=new Map();
 for(let i of G.pts)for(let j of G.pts)if(i<j){
 let n=b[i]-b[j],e=U[i]-U[j],h=gcd(n,e); if(e<0)h=-h;
 n/=h;e/=h;if(P.every(p=>n%p&&e%p&&((a*e-n)%gcd(M,p)===0))) R.set(n+'/'+e,[n,e]);
 }
 for(const [n,e] of R.values()) for(const [L,w] of Lset){
 const group=U.map((o,i)=>[e*b[i]-n*o,o%L].join('/'));let best=0;
 for(const z of gaps){
 if(z.hi-z.lo<=best)break;
 const x=[z.lo,...z.pts.map(i=>b[i]),z.hi];
 for(let i=0;i<x.length-1;i++){
  const mask=new Map();
  for(let j=i+1;j<x.length;j++){
   if(j>i+1){const k=z.pts[j-2],v=group[k],m=(mask.get(v)??full)&count[k];if(!m)break;mask.set(v,m);}
   best=Math.max(best,x[j]-x[i]);
  }
 }
 if(best===d)break;
 }
 if(best<d){stats.push([a,n,e,d,best,L]);basket.set(d+','+best,(basket.get(d+','+best)??0)+w);}
 }
 }
 return {count:stats.length, largest:stats.sort((x,y)=>(1/y[4]-1/y[3])-(1/x[4]-1/x[3])).slice(0,10),basket:[...basket].sort()};
}
const checks=[[[2],["6236025459497885808","27846917654160388068"]],[[3],["3930262759159732022","19655941341400104110"]],[[5],["4735130018152878358","26335917505785393896"]],[[17],["5534836796625472932","25446862989246460812"]],[[19],["4565380353052647956","25147868722375448634"]],[[727],["4668193704640916482","25773037387085871960"]],[[1151],["4668193704640916482","25773037387085871960"]],[[3,17],["7249201686836041306","22503364007574571646"]]];
for(const [P,want] of checks){
 const got=[W,[W[0],W[107]]].map(w=>{
  const v=calc(w,P);let z=0n;
  for(const [pair,c] of v.basket){const [d,g]=pair.split(",").map(BigInt);
   z+=BigInt(c)*(10n**15n*10010n*(d-g)/(d*g));
  }
  return String(z);
 });
 if(got.join()!==want.join())throw Error("slope tally");
}
```
