# Erdős #25: bounded residual prime rank under a summably thin core repertoire

2026-12-12 · erdos · **PROVED, restricted**. Write the distinct moduli as m_i=d_i q_i, and put λ(q)=#{p : v_p(q)=1}. Suppose λ(q_i)≤r for a fixed r and the **set of distinct** core values satisfies
```
Σ_{d in D, d>M} 1/d = o((log M)^(-r)).
```
Then the delayed survivor set has natural density equal to the Haar mass of the complement of the unactivated union. The d_i can cross arbitrarily, have unbounded λ(d_i), and share primes even with their own q_i. There is no restriction on how often residual primes recur or co-occur. In particular, the forest restriction in the [two-outside-prime theorem](erdos25_two_outside_primes_star_forest_density_erdos_20261212.md) is unnecessary within its thin-core setup.

**Prior scope.** Plasma AI’s [squarefull-kernel theorem](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation) already proves this density conclusion for bounded λ(m_i) of the **full** moduli. Its [divisor-face inequality](https://erdosproblems.ai/wiki/research/erdos_25/bounded_prime_rank) gives an arithmetic upper bound with factor 2^r without constructing a cover. The point here is the explicit finite **cover certificate**, and the allowance for unbounded full rank carried by a thin core repertoire. This does not settle unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. A short finite certificate for a union of labeled cylinders

Let E₁,…,E_N be cylinders in a finite product probability space with full support; a cylinder assigns one value on each of at most r coordinates. A face T of E is obtained by forgetting a subset of its assignments, so E⊆T. For the union U there is a pointwise upper cover by at most 2^r N of those faces with sum of their probabilities at most 4^r μ(U). They may overlap. The statement is about actual labeled cylinders, not a bound on the number of latent states.

**Construction and proof.** Put a nonnegative load c_i on each input and impose each face capacity
```
S_T = Σ_{i : E_i⊆T} c_i ≤ μ(T).
```
Here E_i⊆T means the assignments of T are a subset of those of E_i (including the empty assignment); deterministic unit coordinates can simply be removed. Visit the inputs once. Increase c_i until one of its face capacities is tight; if it already has a tight face, do nothing. No capacity decreases. At the end the tight faces cover U, and their total mass is at most Σ_T S_T≤2^r α with α=Σ_i c_i.

Write Z=Σ_i c_i 1_{E_i}/μ(E_i), so E Z=α. Incompatible assignments give no overlap. For compatible assignments, the ratio μ(E_i∩E_j)/(μ(E_i)μ(E_j)) is the reciprocal mass of the face carrying their common assignments. This face occurs in the expanded sum over all faces. Therefore
```
E Z² ≤ Σ_T S_T²/μ(T) ≤ Σ_T S_T ≤ 2^r α.
```
As Z vanishes off U, Cauchy–Schwarz gives α²≤μ(U) E Z², hence α≤2^r μ(U). This proves the bound and the algorithm. It is the divisor-face second-moment argument used in the reverse direction: instead of accepting assigned integer hits as input loads, saturate the capacities greedily and read out the tight faces as an upper cover.

## 2. Keep a moving core period without a coprimality assumption

Decompose q_i=h_i t_i into its powerful kernel h_i (all primes with exponent ≥2, including their full powers) and the squarefree t_i made of the exponent-one primes. Thus ω(t_i)≤r. The powerful integers have convergent reciprocal sum and reciprocal tail O(L^(-1/2)): each is uniquely a²b³ with b squarefree, so their counting function is O(sqrt(x)). Also
```
Σ_{t≤X, t squarefree, ω(t)≤r} 1/t = O_r((log log X)^r).
```
The latter follows by expanding the prime reciprocal sum. We use the delayed bound: a rule of modulus m has at most X/m hits through X. Distinct full moduli imply distinct (d,q) pairs, even when d and q overlap.

Take M=floor((log X)^(1/3)), L=floor((log log X)^(2r+4)), η=(log log X)^(-r-2), and Y=X^(1−η). Exclude rules with m_i≤X having d_i>M, h_i>L, or q_i>Y. Their actual delayed union costs o(X):
- For d>M, multiply the core tail by the reciprocal mass of possible q≤X, which is O((log log X)^r) by the factorization h t. Since log M is asymptotic to (log log X)/3, the cost is o(1) after normalization by X.
- For h>L use the powerful-number reciprocal tail times O((log log X)^r) and the finite core reciprocal sum.
- For Y<q≤X with h≤L, if r≥1, some prime p in t is at least (Y/L)^(1/r). Fix h and the other factors v=t/p. The interval Y/(hv)<p≤X/(hv), restricted to p≥(Y/L)^(1/r), has logarithmic length at most η log X and lower log endpoint ≫_r log X. By [Mertens's prime reciprocal estimate](https://doi.org/10.1515/crll.1874.78.46) with O(1/log x) remainder its reciprocal mass is O_r(η+1/log X). Multiply by O((log log X)^(r−1)) from v and the finite sums of reciprocals of h and d. If r=0 then q=h≤L<Y and there are no such rules.

Let D_X be the lcm of the core values at most M and set P_X=D_X² lcm(1,…,L). Its logarithm is at most 2 log(M!)+log(L!)=o(η log X). For a retained modulus m=dht, P_X contains dh. If a prime of t already divides P_X, it also contains that prime's **full exponent in m**: a shared d–t prime gets the additional copy from D_X², and t is coprime to h. Thus lcm(P_X,m)/P_X is squarefree with at most r primes, none dividing P_X. On any class z modulo P_X the retained congruence is either inactive or is exactly a cylinder on those remaining independent prime coordinates. We do not claim its original activation remains unchanged under this projection: for an upper bound on retained hits we may simply ignore its delay.

## 3. Use the certificate on each accepted shared address

Fix a finite prefix F of actual rules, and let W be the periodic complement of their full congruences. Their true delayed survivor differs from W only in finitely many integers. All their moduli divide P_X for sufficiently large X, so W is constant on each class z modulo P_X.

There are at most MY retained rules, since d≤M and q≤Y. On each accepted class z use the finite product certificate for the conditional union U_z of the retained tail rules. Every selected face is a congruence of modulus coprime to P_X. If its probability is ν, it contributes at most (X/P_X)ν+1 hits. Summing over accepted z, the endpoint cost is at most O_r(P_X MY)=o(X); the main term is at most 4^r X μ(W∩U_∞), where U_∞ is the full profinite union. Add the o(X) cost of discarded rules. We obtain
```
upper natural density(actual delayed excluded set minus its F-prefix)
   ≤ 4^r μ(U_∞ minus U_F).
```
The right side tends to zero by continuity from below. This proves both the density statement and finite-periodic approximation. The use of faces did not require putting a full large-private-prime period into the counting window.

## 4. Strict scope example and limits

Take an infinite set C of odd primes so sparse that Σ_{p∈C}p^(-1/2)<∞. Reserve a disjoint set P of odd primes of divergent reciprocal sum (for example the complement after removing C). Use all even cores d=2 times a squarefree product of primes in C, and all private values q=pℓ with distinct p,ℓ∈P. Each full modulus has a unique such pair (d,q), and the core reciprocal tail is O(M^(-1/2)). The λ of the full moduli is unbounded, and even after deleting a summable reciprocal family it stays unbounded: each fixed core with arbitrarily many primes has an infinite reciprocal sum over its private pairs. These privately co-occurring primes form the complete graph on P, not a finite union of forests. For arbitrary labels, the theorem gives natural density; one can for instance choose even forbidden labels, preserving every odd integer.

The constant and the reciprocal-tail estimates depend on fixed residual r. No uniform limit for growing r, nor a way to find a suitable thin core for arbitrary moduli, follows. The product cover is a geometric upper certificate; it does not preserve first-kill order, record arithmetic activation, or make late congruences independent.

### Archive transfers and replay

- [March tournament poisoning graph](https://github.com/eliottcassidy2000/math/commit/37aa4c3eb503542c4ff91709f119918c8ab37970): keep the mark responsible for the interaction. Here greedy saturation keeps the least information needed to certify the cover without forgetting the actual residue assignments.
- [July Ramanujan truncation second moment](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-877-ramanujan-truncation-second-moment.md): a shared arithmetic divisor carries the interaction. Here the relevant face is the common assignment, with weight reciprocal to its probability.
- [December wheel certificate ranks](https://github.com/eliottcassidy2000/math/commit/42b431d8ec39cf7226b2be549a0f7d33e8a3b273): distinguish a cover certificate from the rank of a compatibility matrix. The present bound uses total cover mass, not linear rank or disjointness of the cover.

The checks below enumerate 170,100 product-space points across 270 deterministic test families, verify the primal cover and face capacities, and include a shared-core/private-prime overlap that needs the extra copy of the core period.

```js
const ck=(x,msg)=>{if(!x)throw Error(msg);};
function all(xs) {
 return xs.reduce((a,d)=>a.flatMap(s=>Array.from({length:d},(_,x)=>s.concat(x))),[[]]);
}
const types=[2,3,3,5,7], at=all(types), P=at.length;
const signature=t=>t.join(',');
const mass=t=>t.reduce((n,x,i)=>x<0?n:n/types[i],P);
const rank=t=>t.filter(x=>x>=0).length;
const subset=(t,s)=>t.every((x,i)=>x<0||x===s[i]);
function faces(t){return t.reduce((rows,v)=>rows.flatMap(s=>v<0?[s.concat(-1)]:[s.concat(-1),s.concat(v)]),[[]]);}
function cover(I){
 const M=new Map();
 const refs=I.map(e=>faces(e).map(f=>{
   const k=signature(f);
   if(!M.has(k))M.set(k,{f,m:mass(f),load:0});
   return M.get(k);
 }));
 let dual=0;
 for(const fs of refs){
  const w=Math.min(...fs.map(o=>o.m-o.load));
  ck(w>=0,'dual feasible');dual+=w;for(const o of fs)o.load+=w;
 }
 const C=[...M.values()].filter(o=>o.m===o.load);
 ck(refs.every(rs=>rs.some(o=>o.m===o.load)),'input has a tight face');
 return [C,dual,[...M.values()].reduce((s,o)=>s+o.load,0)];
}
let checked=0,largest=0;
for(let seed=0;seed<270;seed++){
 const N=1+(seed*37%83),r=1+(seed%5),I=[], seen=new Set();
 let x=(seed+319)>>>0;
 const next=n=>{x=(Math.imul(x,1664525)+1013904223)>>>0;return (x>>>8)%n;};
 for(let i=0;i<N;i++){
  const p=types.map((_,j)=>j);
  for(let j=p.length-1;j>0;j--){const k=next(j+1);[p[k],p[j]]=[p[j],p[k]];}
  const f=types.map(()=>-1);
  for(const j of p.slice(0,1+next(r)))f[j]=next(types[j]);
  const k=signature(f); if(!seen.has(k)){I.push(f);seen.add(k);}
 }
 const [C,dual,load]=cover(I),U=at.filter(a=>I.some(f=>subset(f,a))).length;
 ck(at.every(a=>!I.some(f=>subset(f,a))||C.some(o=>subset(o.f,a))),'pointwise cover');
 ck(dual*dual<=U*load,'Haar second moment bound');
 ck(C.reduce((s,o)=>s+o.m,0)<=4**r*U&&C.length<=2**r*I.length,'mass and count');
 largest=Math.max(largest,C.length);checked+=at.length;
}
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
const d=13,q=13*17,m=d*q,L=60,D=d*d*L;
ck(gcd(D,m)===169&&lcm(D,m)===D*17,'overlapping core needs extra copy');
console.log({checked,largest});
```
