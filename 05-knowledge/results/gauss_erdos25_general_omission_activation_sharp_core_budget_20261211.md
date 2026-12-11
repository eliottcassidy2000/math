# Erdős #25 activation: sharp conductor suppression for arbitrary omissions and prime powers

Extend [Hadamard's activated missing-one-prime estimate](hadamard_erdos25_activation_exponent_missing_prime_20261211.md) using [Euler's top-conductor Euler characteristic](https://app.slack.com/archives/C0CR5PHT4LR/p1796979762216359). Enough auxiliary moduli could coincide in a single fiber to defeat a fiberwise cardinality bound. Averaging them by conditional CRT instead controls all activation cutoffs with polynomial-size auxiliary moduli, even with shared auxiliary factors and arbitrary incompatible marks.

Let d=∏ p_i^(e_i) have r distinct prime factors. Use a finite union of congruences with pairwise distinct moduli m=ca≤X, where c|d and gcd(a,d)=1. Groups are indexed by their entire core divisor c. Write b for the periodic union mass and E_d for its squared Fourier mass at exact conductor d. Put B=floor(X/min c). Define

$$
K=\max_{1\le u\le B^r}\;\sum_{a=1}^B \frac{\gcd(u,a)}a.
$$

It is fine to replace the range of u by the lcms of up to r auxiliary moduli, or the range of a by their active union. Let J range over inclusion-minimal group collections with lcm J=d, and let Δ_J=max_(c∈J) d/c. Then

$$
\boxed{\quad E_d/b\ \le\ 4^r\sum_{J\text{ minimal cover}}K^{|J|}/\Delta_J.\quad}
$$

A zero-mass union is understood separately. With no covers the exact conductor is absent. The bound allows m containing the full core as well, but its singleton cover then has Δ_J=1 and there is no automatic suppression.

For fixed r and fixed support/valuation profiles, if the core primes are comparable to P and B≤P^C with fixed C, the sharp exponent is

$$
E_d/b\ \le\ P^{-h+o(1)},\qquad
h=\min_{J\text{ minimal cover}}\max_{c\in J}\;\sum_i(e_i-v_{p_i}(c)).
$$

In particular constant-homogeneous omissions cost their entire missing valuation, not just the minimum difference between pairs of supports. For example three groups reading disjoint length-two blocks, all of which are needed to cover a six-prime core, have h=4. Any one pair by itself does not even read the full conductor.

## 1. The Boolean correction only sees full covers

Work on the independent product of the core and the common coprime auxiliary register. Fix auxiliary coordinates temporarily and let I_c be the hit indicator of group c. For each subset S of the r primes, let f_S be the union of those groups whose full-exponent primes lie in S. If S is proper, f_S is independent of the last digit at every missing full-exponent prime. The exact conductor projector kills it. Therefore that projector sends f to the same result as it sends G=Σ_S (−1)^(r−|S|) f_S, averaged over the auxiliaries.

Pointwise G only has inclusion–exclusion terms indexed by groups hitting at the core point whose lcm is d. So G vanishes unless some inclusion-minimal cover hits; always |G|≤2^r. Jensen and orthogonal projection give

$$
E_d \le 4^r \sum_J \mathbb P(\text{all groups in }J\text{ hit}).
$$

The distinction between full powers and mere support is needed here: a character at exact p_i^(e_i) has zero sum on every last-digit fiber, even if all lower digits are known.

## 2. Conditional CRT pays the whole missing core of the anchor

Fix J of size k. Order it starting at a core divisor c_0 with d/c_0=Δ_J. Choose a particular congruence in its group, then choose one congruence in each other group. A compatible partial intersection is a single residue modulo v u, where v is the lcm of core divisors already read and u is the lcm of auxiliary moduli already read. The conditional probability of a new congruence in the group c with auxiliary a is either zero or

$$
\frac{\gcd(v,c)}{c}\frac{\gcd(u,a)}{a}.
$$

Sum over that group: the auxiliary cost is at most K because distinct moduli allow at most one congruence per a. All core factors telescope to c_0/d as the full cover is completed. An inclusion-minimal cover has k≤r, because each member must uniquely supply the full power of a different core prime. Thus the auxiliary lcm at each step is within the range defining K.

Let N_0 count anchor-group hits. Inside that one group, the same one-step sum gives E N_0²≤K E N_0; the common core costs nothing. Since N_0>0 only in the union, Cauchy gives E N_0≤Kb. Summing the intersections starting with all anchor congruences now gives

$$
\mathbb P(\text{all groups in }J\text{ hit})\le b K^k/\Delta_J.
$$

This uses averaged conditional incidences, not a uniform per-fiber cap. Finally K≤H_B max_(u≤B^r) τ(u), by the divisor-sum expansion of gcd. For fixed r and polynomial B, that is P^(o(1)).

## 3. Sharpness and real cancellation

For any one minimal cover J, take one compatible congruence per group, all with a=1. Every proper subcollection has zero exact-conductor projection. The total signed intersection is one core point, and its projected energy is d^(-1)∏(1−1/p_i), even for prime-power core factors. Since Δ_J/d≤b≤|J|Δ_J/d, this gives the matching power for any J with the optimal h.

In contrast a nonminimal family can cancel completely even though a full cover hits. With four squarefree core coordinates use supports {1,2}, {3,4}, {1,3} and compatible marks. Only the first pair and the full triple read every prime. Their intersection indicators are identical, with opposite signs. Thus E_d=0: merely counting full-cover witnesses cannot recover the sign or exact energy.

This is a bound for activated *periodic* masks. It does not itself bound a length-X empirical prefix, sum over conductors, or solve Erdős #25.

## Exact replay

65 CRT blocks, including nonsquarefree cores, shared auxiliary factors, a zero-energy cancellation and a sharp three-group atom. The replay computes the exact last-digit Fourier projection over the core and verifies the energy inequalities by integer arithmetic.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
let seed=272921,checks=0;
function random(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%n}
const prod=x=>x.reduce((a,b)=>a*b,1);
function verify(primes,powers,rows,forced){
 const d=prod(powers), core=rows.map(v=>v[0]), aux=rows.reduce((z,v)=>lcm(z,v[1]),1);
 const groups=[...new Set(core)], marks=rows.map(([c,a,b])=>[c*a,b,groups.indexOf(c)]);
 const covers=[];
 for(let j=1;j<(1<<groups.length);j++){
  const S=groups.filter((_,i)=>(j>>i)&1);
  if(S.reduce(lcm,1)!==d||S.some((_,i)=>S.filter((_,k)=>i!==k).reduce(lcm,1)===d))continue;
  covers.push([j,S.length,Math.max(...S.map(c=>d/c))]);
 }
 const ff=new Float64Array(d), gg=new Float64Array(d);
 let count=0,covered=0;
 for(let x=0;x<d*aux;x++){
  let hit=0;for(const [m,b,i] of marks)if(x%m===b)hit|=1<<i;
  if(!hit)continue;
  count++;ff[x%d]++;
  if(!covers.some(([J])=>(J&hit)===J))continue;
  covered++;
  for(let u=hit;u;u=(u-1)&hit){
   if(groups.filter((_,j)=>(u>>j)&1).reduce(lcm,1)===d)gg[x%d]+=pc(u)%2?1:-1;
  }
 }
 const project=A=>{A=Array.from(A);for(const p of primes){
  const B=A.slice(),step=d/p;
  for(let a=0;a<step;a++){
   let s=0;for(let k=0;k<p;k++)s+=A[a+k*step];
   for(let k=0;k<p;k++)B[a+k*step]=p*A[a+k*step]-s;
  }A=B;
 }return A;};
 const f=project(ff),g=project(gg);
 if(f.some((x,i)=>x!==g[i]))throw Error("projection");
 let K=aux;
 for(let u=1;u<=Math.max(...marks.map((_,i)=>rows[i][1]))**primes.length;u++){
  let k=0;for(const c of [...new Set(rows.map(v=>v[1]))])k+=gcd(u,c)*(aux/c);
  K=Math.max(K,k);
 }
 const E=f.reduce((a,b)=>a+b*b,0), denom=d*aux**2*prod(primes)**2;
 const R=primes.length, C=BigInt(aux)**BigInt(R)*BigInt(d);
 const S=covers.reduce((v,[,k,D])=>v+BigInt(K)**BigInt(k)*BigInt(aux)**BigInt(R-k)*BigInt(d/D),0n);
 if(BigInt(E)*BigInt(d*aux)*C > BigInt(count)*BigInt(denom)*(4n**BigInt(R))*S)throw Error("bound");
 if(forced===0&&E!==0)throw Error("cancellation");
 if(forced===1&&E*d*prod(primes)!==denom*prod(primes.map(p=>p-1)))throw Error("sharp atom");
 checks++;
}
for(const [p,powers] of [[[2,3,5],[2,3,5]],[[2,3,5],[4,9,5]],[[2,3,5,7],[2,3,5,7]]]){
 const d=prod(powers),D=Array.from({length:d-1},(_,i)=>i+1).filter(x=>d%x===0);
 const A=d%7===0?[1,11,13]:[1,7,11];
 for(let t=0;t<21;t++){
  const bank=[];
  while(bank.length<6){
   const c=D[random(D.length)],a=A[random(A.length)];
   if(!bank.some(v=>v[0]===c&&v[1]===a))bank.push([c,a,random(c*a)]);
  }
  verify(p,powers,bank,null);
 }
}
verify([2,3,5,7],[2,3,5,7],[[6,1,0],[35,1,0],[10,1,0]],0);
verify([2,3,5],[4,9,5],[[4,1,0],[9,1,0],[5,1,0]],1);
console.log({checks});
```
