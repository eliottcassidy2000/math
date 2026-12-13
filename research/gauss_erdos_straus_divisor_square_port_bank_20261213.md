# One divisor-square bank unifies two Erdős–Straus searches

For an odd prime p, the standard Type II chart takes
```
p=4huv−(u+v)/t,             (x,y,z)=(huv,phtu,phtv).
```
In fact every Type II solution is in this chart: write y/p=g u, z/p=g v with coprime u,v. Then (4x−p)g uv=x(u+v), so uv|x, write x=h uv, and use gcd(h,4x−p)=1 to obtain 4x−p|(u+v), hence g=ht. Without insisting on primitive u,v the chart still gives a solution, since x=huv≤p/2 whenever the displayed identity holds. The marked factors `4htu−1,4htv−1` multiply to `4ht²p+1` and each is −1 mod 4ht.

**Prime-edge dictionary.** For a prime q≡3 mod 4 set a=(q+1)/4. All contacts from q, allowing h,t,u to vary, are exactly
```
p ≡ −(4r)^(−1) mod q,       r positive, r|a².
```
Multiplicities are kept until equal p-residues are explicitly merged. Indeed mark a divisor t of d=ht and require d|a. Then q=4d u−1 with u=a/d, and the contact mark is r=d t. Every r|a² is a product d*t with t|d|a: for each prime exponent j of r against exponent e of a, take the d exponent min(j,e) and the t exponent j−min(j,e). Recover h=d/t and v=((4r p+1)/q+1)/(4d); along a contact it is a positive integer. All r are quadratic residues mod q: for odd primes l|a, reciprocity gives (l/q)=1 from q≡−1 mod 4l, and 2|a implies q≡7 mod 8. Thus all contacts lie on a single Paley shore.

The [scale-one bank](https://github.com/eliottcassidy2000/math/commit/0665ed1b4b0c8729ea87737ff163bcfb59b313c3) is the restriction d=t, giving r a square. [Hadamard's divisible-pair bank](https://github.com/eliottcassidy2000/math/commit/4903167897acaae3407834d8a316126b7e85a03c) is the restriction u=1, so d=a and the contact becomes p≡−t^(-1) mod q. They are two different sections of the same divisor-square book.

## An unconditional bound using only prime ports

There are constants c,C>0 so that, among p≤X, at most `O(X exp(−c(log X)^(2/3)))` primes avoid the entire bank with `q<=exp(C(log X)^(1/3))`. In fact the proof only needs h squarefree and d=ht below q^(1/4). This bound matches the classical 2/3 exponent for the unrestricted exceptional set in a restricted search. It is not an improvement on [Dahan's stronger broader-family bound](https://arxiv.org/abs/2611.08717) or a pointwise proof.

For Y<q≤2Y, use d≤Y^(1/4) with q≡−1 mod 4d. Inside each d use every squarefree h|d, and t=d/h. The r=h t² are all different, including across different d, by unique squarefree part. They are ≤d²≤sqrt(Y)<q, so distinct integer marks remain distinct mod q. Let rho(q) count these contacts (or use all of them). Write w(d)=2^omega(d). By Bombieri–Vinogradov and elementary weighted Cauchy–Schwarz,
```
sum rho(q) >= (li(2Y)−li(Y)) sum_{d≤Y^(1/4)} w(d)/phi(4d)
               − O_A(Y/log^A Y)
            >> Y log Y.
```
For completeness each error E(d) in the interval is O(Y w(d)/d) by the trivial progression count and d/phi(d)≤w(d). Thus sum w(d)² |E(d)| is at most O(Y(log Y)^8), since 8^omega(d)≤tau_8(d) and the harmonic convolution bound gives the eighth power. The unweighted absolute sum of errors has any logarithmic saving by Bombieri–Vinogradov and the weighted estimate follows. The reciprocal main term is ≫(log Y)²: open w(d)=sum_{h|d}mu²(h), restrict h≤sqrt(D) with D=Y^(1/4), and use a harmonic sum ≫log D in the quotient and ≫log D over squarefree h (which have positive lower density). This uses only the standard [shifted-prime divisor opening](https://doi.org/10.1016/j.aim.2021.108076) and Bombieri–Vinogradov.

Consequently sum_{q≤z} rho(q)/q≫(log z)². Thin the residue lists, if needed, so that this sum lies in [a₀(log z)²,a₀(log z)²+1] for a fixed small a₀>0. All contacts are on one Paley shore, so rho(q)<q and each added summand is ≤1/2. In the Euler product prod(1+rho(q)/(q−rho(q))), normalize weights of squarefree products D as probabilities. The expected log D is sum rho(q)log(q)/q, at most (a₀(log z)²+1) log z, hence ≤ (log X)/4 for z=exp(C(log X)^(1/3)) with C sufficiently small. At least half the weight has D≤sqrt X, while the full weight is at least exp(a₀(log z)²). The arithmetic large sieve now proves the bound as in the [one-scale note](https://github.com/eliottcassidy2000/math/commit/0665ed1b4b0c8729ea87737ff163bcfb59b313c3).

## Exact pointwise barrier: composite ports are necessary at 3361

For q≤10,000 and odd primes p≤1,000,000, the square section certifies 77,685 primes, the union of the two sections 78,450, and the full divisor-square bank 78,496 of 78,497. Only 3361 remains. This is not a cutoff artefact: **no q prime at any size can be a port for 3361**. The complete Type II rectangle scan has exactly two witnesses (up to swapping u,v):
```
(h,u,v,t) = (5,5,34,1)   -> factors 99,679
(h,u,v,t) = (29,1,29,10) -> factors 1159,33639.
```
Both ports in both witnesses are composite. The exhaustive scan uses u≤v, h bounded by 4h−2≤p, u²(4h−2)≤p, and `p/(4hu)<v≤(p+u)/(4hu−1)` (since d≤u+v). This establishes a genuine limit of the prime-edge reformulation without giving an Erdős–Straus counterexample. Composite-port constructors, or other solution types, are essential for a universal proof.

Two standalone JavaScript replays: the finite contact census with integer fraction checks, and the complete 3361 rectangle scan.

```js
"use strict";
const N=1000000,Q=10000,prime=new Uint8Array(N+1).fill(1);prime[0]=prime[1]=0;
for(let i=2;i*i<=N;i++)if(prime[i])for(let j=i*i;j<=N;j+=i)prime[j]=0;
function inv(a,p){let b=p,s=1,t=0;while(b){const k=Math.floor(a/b);[a,b]=[b,a-k*b];[s,t]=[t,s-k*t]}if(a!==1)throw Error("inverse");return (s%p+p)%p}
function contacts(a,doubled){
 let ft=[[1,1]],n=a;
 for(let l=2;l<=n;l++){if(n%l)continue;let e=0;while(n%l===0){n/=l;e++}
  const g=[],cap=doubled?2*e:e;let d=1,t=1;
  for(let j=0;j<=cap;j++){if(j){if(j<=e)d*=l;else t*=l}for(const [s,r] of ft)g.push([s*d,r*t])}
  ft=g;
 }return ft;
}
function count(){
 const mark=new Uint8Array(N+1), unscaled=new Uint8Array(N+1), pair=new Uint8Array(N+1);
 let full=0,restricted=0,twobank=0,overlap=0,dups=0,factorHits=0;
 for(let q=3;q<=Q;q+=4)if(prime[q]){
  const a=(q+1)/4,tab=new Map(),A=new Set(),B=new Set();
  for(const [d,t] of contacts(a,true)){
   const r=q-inv((4*d*t)%q,q);
   if(tab.has(r))dups++;else tab.set(r,[d,t]);
  }
  for(const [d] of contacts(a,false)){A.add(q-inv((4*d*d)%q,q));B.add(q-inv(d%q,q))}
  for(const r of A){if(B.has(r))overlap++;for(let p=r;p<=N;p+=q)if(p>2&&prime[p])unscaled[p]=1}
  for(const r of B)for(let p=r;p<=N;p+=q)if(p>2&&prime[p])pair[p]=1;
  for(const [r,[d,t]] of tab)for(let p=r;p<=N;p+=q)if(p>2&&prime[p]&&!mark[p]){
   const h=d/t,u=a/d,v=((4*d*t*p+1)/q+1)/(4*d);
   if(!Number.isInteger(h)||!Number.isInteger(v)||!Number.isInteger(u)||v<1)throw Error("invalid lift");
   const P=BigInt(p),H=BigInt(h),U=BigInt(u),V=BigInt(v),T=BigInt(t),x=H*U*V,y=P*H*T*U,z=P*H*T*V;
   if(4n*x*y*z!==P*(x*y+x*z+y*z)||x>=P)throw Error("identity");
   mark[p]=1;factorHits++;
  }
 }
 const first=[];
 for(let p=3;p<=N;p++)if(prime[p]){full+=mark[p];restricted+=unscaled[p];twobank+=unscaled[p]||pair[p];if(!mark[p]&&first.length<10)first.push(p)}
 return {N,Q,full,restricted,twobank,overlap,dups,factorHits,first};
}
console.log(count());
```

```js
const p=3361;function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true}
let hits=0,best=Infinity,reps=[];
for(let h=1;4*h-2<=p;h++)for(let u=1;u*u*(4*h-2)<=p;u++){
 const lo=Math.max(u,Math.floor(p/(4*h*u))+1),hi=Math.floor((p+u)/(4*h*u-1));
 for(let v=lo;v<=hi;v++){const d=4*h*u*v-p;if((u+v)%d)continue;const t=(u+v)/d;hits++;console.log({h,u,v,t,A:4*h*t*u-1,B:4*h*t*v-1});
  for(const a of [u,v]){const q=4*h*t*a-1;if(prime(q)&&q<best){best=q;reps=[h,u,v,t]}}
 }
}
console.log({p,hits,best,reps});
```

### Extending the finite scan

At ten million, the same full bank with q≤10,000 certifies 664,568 of the 664,578 odd primes. Increasing the prime cutoff to 23,399 handles nine of the ten misses, again leaving only 3361, which the preceding exhaustive scan shows cannot have a prime port at all. A single composite port q=99 then covers the remaining case in this finite range. Here is a standalone replay for the nine additional witnesses, starting with the ten misses from the first replay at N=10,000,000. At that N remove the truncation `first.length<10` if using the first replay for a general larger scan.

```js
const bound=23399,odd=[1279177,2098363,5018833,5728867,7471591,7555927,9171607,9699769,9744001],out=new Map(),spf=new Uint16Array(bound+1);
for(let i=2;i*i<=bound;i++)if(!spf[i])for(let j=i*i;j<=bound;j+=i)if(!spf[j])spf[j]=i;
for(let q=10003;q<=bound;q+=4)if(!spf[q]){
 let a=(q+1)/4,n=a,R=[[1,1]];
 while(n>1){let l=spf[n]||n,e=0;while(n%l===0){n/=l;e++}const S=[];let d=1,t=1;for(let j=0;j<=2*e;j++){if(j){if(j<=e)d*=l;else t*=l}for(const [x,y] of R)S.push([x*d,y*t]);}R=S;}
 for(let [d,t] of R)for(const p of odd)if(!out.has(p)&&((4*d*t)%q)*(p%q)%q===q-1){
  const h=d/t,u=a/d,v=((4*d*t*p+1)/q+1)/(4*d);
  const [P,H,U,V,T]=[p,h,u,v,t].map(BigInt),x=H*U*V,y=P*H*T*U,z=P*H*T*V;
  if(4n*x*y*z!==P*(x*y+x*z+y*z))throw Error("bad");
  out.set(p,{q,h,u,v,t});}
 if(out.size===odd.length)break;
}
console.log({out:[...out],remain:odd.filter(p=>!out.has(p))});
```
