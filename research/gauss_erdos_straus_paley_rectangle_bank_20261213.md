# Erdős–Straus via marked Paley contacts and area-one lattice data

We consider the following narrow Type II chart, with scale multiplier fixed to 1 in the unnormalized parameters:
```
p = 4uv − d,     d=(u+v)/t,     u,v,t,d positive integers.
```
It gives the denominators `uv, ptu, ptv`; since `u+v≤2uv`, the first is at most p/2 and is not divisible by p for prime p. This is a specialization of the standard [Elsholtz–Tao Type II parameters](https://arxiv.org/abs/1107.1010), not a new parametrization of all solutions.

**Result for this restricted chart.** For some absolute constants c,C>0, all but `O(X exp(−c sqrt(log X)))` primes up to X have such a solution using a marked prime q and a parameter t with `q<=exp(C sqrt(log X))` and `t|(q+1)/4`. All residues tested at each q are distinct and one-sided in Paley(q). This is a density and search result for a restricted chart, not an improvement on the best unrestricted exceptional-set bound or a solution for every prime. In fact the chart itself misses p=13 and 99 primes below one million.

## Geometry and exact conversion

The vectors `(4u,1)` and `(d,v)` give a lattice parallelogram of oriented area p. The closing condition is that the edge labels `u,v` add to a multiple `t*d` of the marked side parameter d. Multiplying the endpoint labels gives the exact divisor matching
```
(4tu−1)(4tv−1)=4t²p+1.
```
Conversely, two positive factors in residue −1 mod 4t give positive integer u,v and the displayed area-and-closure condition: expansion gives `t(4uv−p)=u+v`. The divisor involution preserves residue −1 because its product is 1 mod 4t.

Now take a prime q≡3 mod 4 and a mark t dividing (q+1)/4. If `p≡−(4t²)^{-1} mod q`, the first factor can be q, recovering `u=(q+1)/(4t)`. The other factor is automatically −1 mod 4t and recovers v. Thus an edge from the residue of p to the marked slot t is a constructive certificate, not merely a probabilistic count.

For each q the slots give `rho(q)=tau((q+1)/4)` distinct p residues: if two marks give the same residue then they are equal up to sign modulo q, and both lie in [1,(q+1)/4]. Every contacted residue is a nonsquare, since −1 is a nonsquare and 4t² is a square. Orient the Paley tournament by `a -> b` when b−a is a square: all contacted residues have arcs to 0. This realizes the local graph geometry, while incidence with the marked divisor slots is what carries the constructive information. For any fixed finite prime list, primes p≡1 modulo its product miss every slot; this does not assert anything about animated searches using growing q or composite factors.

## Counting the contact bank

1. For q in [Y,2Y] and t≤Y^(1/4), the condition t|(q+1)/4 is exactly `q≡−1 mod 4t`. By Bombieri–Vinogradov in the prime-counting form (on the interval with a difference of two endpoints),
```
sum_{Y<q<=2Y, q≡3 mod4} rho(q)
  >= (li(2Y)−li(Y)) * sum_{t<=Y^(1/4)} 1/phi(4t) − O_A(Y/log^A Y)
  >> Y.
```
The reciprocal sum is at least one quarter times the harmonic sum. This is the lower-bound opening step of a shifted-divisor average, as in [Titchmarsh-divisor methods](https://doi.org/10.1016/j.aim.2021.108076). Dyadic summation yields `sum_{q<=z} rho(q)/q >> log z`. We can thin to a set of q with this sum between `a log z` and `a log z+1` for an absolute a>0: each term is at most 1/2 so a greedy prefix suffices.

2. For these q let `w(q)=rho(q)/(q−rho(q))`, for other primes let w=0, and extend multiplicatively on squarefree products. The product `P=prod(1+w(q))` is at least `exp(sum rho(q)/q)>=z^a`. Normalize these multiplicative weights as a probability distribution on squarefree products D. Its factors are independent and q is included with probability rho(q)/q. Hence
```
E log D = sum (rho(q)/q) log q <= (a log z+1) log z.
```
With z=exp(C sqrt(log X)) for sufficiently small absolute C, this is at most (log X)/4. Markov's inequality gives at least half the mass on `D<=sqrt(X)`.

3. The [arithmetic large sieve](https://doi.org/10.1017/9781009445030.005) bounds the count of integers in [1,X] avoiding all contacts by `(X+O(Q²))/sum_{D<=Q,squarefree} w(D)`. Apply it at Q=floor(sqrt X), where the denominator is at least P/2. Restricting the resulting bound to primes proves the claim. One can implement the entire search by residue marking without factoring 4t²p+1.

The mechanism is the marked degrees `rho(q)=tau((q+1)/4)`, not a general bound on Paley cycles. [Dahan's growing-depth sieve](https://arxiv.org/abs/2608.24035) uses a wider parameter family; [his subsequent composite-witness preprint](https://arxiv.org/abs/2611.08717) claims a stronger bound for the unrestricted exceptional set. This calculation only concerns the fixed scale-multiplier-one rectangle and prime marked contacts.

## Exact finite comparison

Below one million, 77,685 of 78,497 odd primes are certified with marked prime q≤10,000 (5,615 distinct slots across those q). Of the 812 not caught there, an exhaustive direct search finds 713 in this scale-one chart with no restriction on the factor q, leaving 99 genuine holes in the chart. Seventeen of those fall in the six customary residual classes mod 840. These are holes in this chart, **not** counterexamples to Erdős–Straus. For example at p=3361 the same chart fails, whereas the [fixed-shift Type II chart](https://mathdiscoveries.org/results/erdos-straus-type-ii) succeeds with a different scale multiplier.

The search exhausts u≤v with 2uv≤p and `4uv>p`; from d≤u+v we also get `(4u−1)v≤p+u`. Each accepted prime-contact witness is checked against the original unit-fraction equation by exact integer cross-multiplication.

```js
"use strict";
const N=1000000,Q=10000;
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
  const [P,X,Y,Z]=[p,x,y,z].map(BigInt);
  if(4n*X*Y*Z!==P*(X*Y+Y*Z+X*Z))throw Error("Egyptian identity");
  if(q>largestQ){largestQ=q;hard=[p,t]} 
 }
 return {total,found,contacts,reports,missed,largestQ,hard};
}
const R=run();
function firstH1(p){
 for(let u=1;2*u*u<=p;u++){
  const lo=Math.max(u,Math.floor(p/(4*u))+1),hi=Math.floor((p+u)/(4*u-1));
  for(let v=lo;v<=hi;v++){const d=4*u*v-p;if((u+v)%d===0)return [u,v,(u+v)/d]}
 }
 return null;
}
const six=new Set([1,121,169,289,361,529]);const noH1=R.missed.filter(p=>!firstH1(p));
console.log({...R,missed:R.missed.length,firstMisses:R.missed.slice(0,10),noH1:noH1.length,noH1First:noH1.slice(0,16),mordellMisses:noH1.filter(p=>six.has(p%840))});
```
