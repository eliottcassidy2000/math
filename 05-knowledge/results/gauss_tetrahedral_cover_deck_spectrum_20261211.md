# Deck-group spectrum of tetrahedral four-view covers

2026-12-11. This extends [Euler's tetrahedral cover census](https://app.slack.com/archives/C0CR5PHT4LR/p1796997565954389?thread_ts=1796962312.723429&cid=C0CR5PHT4LR) from a total count to each individual deck-group order and its asymptotic law. Vertex colors and the four base faces are fixed throughout.

Gauge the cover by fixing the three edge permutations at the marked vertex to identity and one face permutation X to the standard n-cycle. A cover is then a pair of n-cycles Y,Z with X Y Z^{-1} also an n-cycle. The remaining action is conjugation by <X>, a cyclic group of order n; its stabilizer is the deck group. Euler's census uses the known count
```
A_m = (1/m) Σ_{j=0}^{m−1} (j! (m−1−j)!)²
```
for the admissible pairs with the first m-cycle fixed. His class-algebra derivation uses that only hooks contribute at an m-cycle.

For d|n put m=n/d, and let U(d) count units a,b modulo d with 1+a−b a unit, with U(1)=1. Locally there are p²−3p+3 ordered possibilities mod p, so
```
U(d) = Π_{p^e || d} p^(2e−2)(p²−3p+3).
F_d  = A_(n/d) d^(2n/d−2) U(d).
```
Here F_d counts admissible pairs fixed by the unique subgroup of order d, not necessarily with exact deck order d. For the wreath-product count, its generator has m orbits of length d. Commuting permutations project to S_m and their cycle-voltage totals add. The projected four monodromies must be m-cycles; X has total 1 after choosing the same generator in each orbit. Each of Y,Z has d^(m−1) lifts for any prescribed total. A face remains a single circuit precisely when its total is a unit.

**Exact distribution.** If E_s counts pairs with deck order exactly s, and N_s counts color-preserving isomorphism types with that deck order, then
```
E_s = Σ_{s|d|n} μ(d/s) F_d,      N_s = (s/n) E_s.
```
Indeed F_d is the sum of E_s over multiples s of d, while each exact-s orbit has n/s members. Thus n=4 has four types with trivial deck and four regular types, with *no* order-two deck; n=6 has 828 trivial, 15 order-two, 12 order-three, and 3 regular types. The independent permutation replay classifies all valid pairs through n=7.

**Asymptotic.** Let n→∞ with smallest prime factor equal to a fixed p, and sample uniformly from isomorphism types. Then
```
Pr(nontrivial deck) = (1+O_p(1/n)) p U(p) (e/n)^[2n(1−1/p)].
```
The conditional deck order given nontriviality is p with probability tending to one. For the uniform fixed-X labeled-pair model omit the leading p. In particular for even n the fractions are asymptotic to 2(e/n)^n and (e/n)^n respectively.

Proof: A_m=2(m!)²/m³ (1+O(m^(-2))), since the two outer inverse binomial squares contribute 2 and the rest total O(m^(-2)). Stirling at m=n/p gives F_p/A_n=(1+O_p(1/n)) U(p)(e/n)^[2n(1−1/p)]. For every other divisor d>1 one has d≥p+1 and F_d≤(m!)²d^(2m)≤n^[2n/(p+1)]. Their entire sum, even multiplied by any fixed power of n, is exponentially smaller than F_p on the n log n scale. Thus all but a negligible part of F_p has exact deck order p, and all other nontrivial orders give negligible counts. Reweighting each labeled pair by s for the isomorphism-type model accounts for the factor p. The asymptotic concerns the actual cover type, not the local affine circuit profile, which cannot see the deck order.

## Exact replay

```js
function gcd(a,b){return b?gcd(b,a%b):a}
function units(d){
 let r=0n;
 for(let a=0;a<d;a++)for(let b=0;b<d;b++)
 if(gcd(a,d)===1&&gcd(b,d)===1&&gcd((a-b+1+d)%d,d)===1)r++;
 return r;
}
const fac=n=>n<2?1n:BigInt(n)*fac(n-1);
function A(m){
 let T=0n;for(let j=0;j<m;j++)T+=(fac(j)*fac(m-1-j))**2n;
 if(T%BigInt(m)) throw Error("normalization");
 return T/BigInt(m);
}
function ds(n){return Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0)}
function fibers(n){
 const F=new Map(ds(n).map(d=>[d,A(n/d)*BigInt(d)**BigInt(2*n/d-2)*units(d)]));
 const E=new Map;
 for(const d of ds(n).reverse()){
   let x=F.get(d);
   for(const [t,v] of E)if(t%d===0)x-=v;
   E.set(d,x);
 }
 return E;
}
function cycles(n){
 const o=[];
 function g(p,left){
  if(!left.length){let a=Array(n);for(let j=0;j<n;j++)a[p[j]]=p[(j+1)%n];o.push(a);return}
  for(let i=0;i<left.length;i++)g([...p,left[i]],left.filter((_,j)=>i!==j));
 }
 g([0],Array.from({length:n-1},(_,i)=>i+1));return o;
}
function brute(n){
 let obs=new Map(ds(n).map(d=>[d,0n]));
 const L=cycles(n).map(a=>{
   const inv=Array(n);for(let i=0;i<n;i++)inv[a[i]]=i;
   let flags=0;
   for(let s=0;s<n;s++)if(a.every((v,i)=>a[(i+s)%n]===(v+s)%n))flags|=1<<s;
   return {a,inv,flags};
 });
 for(const y of L)for(const z of L){
   let x=0,len=0;
   do{x=(y.a[z.inv[x]]+1)%n;len++}while(x!==0);
   if(len!==n)continue;
   let count=0,f=y.flags&z.flags;
   while(f){f&=f-1;count++}
   obs.set(count,obs.get(count)+1n);
 }
 return obs;
}
for(let n=1;n<=7;n++){
 const E=fibers(n),O=brute(n);
 for(const [s,v] of E)if(v!==O.get(s)||(v*BigInt(s))%BigInt(n))throw Error("orbit");
 console.log(n,[...E].reverse().map(([s,v])=>[s,String(v*BigInt(s)/BigInt(n))]));
}
```
