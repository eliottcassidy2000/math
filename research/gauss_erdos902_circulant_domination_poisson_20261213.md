# Erdős #902: sharp random threshold inside prime-order circulant tournaments

Let $p$ be an odd prime. On ℤ/p, choose one sign independently and uniformly for each pair {±d} of nonzero differences, and set $x\to a$ when $x-a$ was selected. Say $S_k$ holds if every $k$-set has a common in-neighbor outside the set. Put
```
u = 2^(-k),  mu = p*u,  N = binom(p,k)/p.
```
In the regime $p=\Theta(k^2 2^k)$, the following hold as $k\to\infty$:

* If `mu - log N -> +infinity`, then S_k holds with probability tending to one.
* If `mu - log N -> -infinity`, then S_k fails with probability tending to one.
* If `mu - log N -> s` is finite, the number of translation classes without a common in-neighbor tends in distribution to Poisson with mean `exp(-s)`.

In particular, for every fixed positive epsilon and all sufficiently large k there are prime-order circulant witnesses with order at most `(log 2 + epsilon) k^2 2^k`, by the prime number theorem. This matches the leading constant of the classical random-tournament upper bound while using only `(p-1)/2` independent bits, rather than `p(p-1)/2`. It is a threshold for uniform random circulants, not a lower bound of this order for the smallest circulant witness, and not a resolution of unrestricted #902. No bibliographic priority claim is made.

## 1. The two kinds of collision

For a k-set A delete its own elements and all midpoints `(a+b)/2` with a,b distinct in A. This removes at most `k+binom(k,2)` candidate x. Each removed x is impossible and each remaining x tests exactly k independent sign bits. Write `E(A,x)` for its success, with probability u. The expected number of successes is `mu_A=mu+O(k^2 u)=mu+o(1)`.

For two candidates (A,x) and (B,y), shared variable indices arise only from
```
x-a =  y-b   <=>  x-y = a-b       (agreement)
x-a = -(y-b) <=>  x+y = a+b       (opposite signs).
```
A reflected coincidence makes the joint probability zero. Otherwise, with `m_AB(d)=|A intersect (B+d)|`, the joint probability is `u^2 2^m_AB(x-y)`. Use the full shared-variable graph, including opposite-sign edges: it is a dependency graph by independence of disjoint sign families. For the candidates of any fixed j target sets its maximum degree is at most `D=2jk^2`, since each pair a,b gives at most one y of each kind. Thus its Suen parameter `delta<=Du=o(1)`. Let Delta sum joint probabilities over unordered dependency edges.

We use [Janson's versions of Suen's inequality](https://doi.org/10.1002/(SICI)1098-2418(199810/12)13:3/4%3C467::AID-RSA15%3E3.0.CO;2-W) in the two standard forms `P(X=0)<=exp(-E X + Delta exp(2 delta))` and `P(X=0)<=exp(-min((E X)^2/(8 Delta), E X/(6 delta), E X/2))` (zero denominators are infinite).

## 2. Uniform control, even for arithmetic progressions

For the single set A write `m(d)=m_AA(d)`. [Pollard's popular-sum theorem](https://doi.org/10.1112/jlms/s2-8.3.460) for A and -A (here `p>2k`) gives `sum_d (m(d)-t)_+ <= (k-t)^2` for integer `0<=t<=k`, since `sum_d m(d)=k^2` and the truncated sum is at least `t(2k-t)`. For `t=0` it is an identity. A consecutive k-interval attains every hinge bound. Expanding `2^m-1=m+sum_{t=1}^{k-1} 2^(t-1)(m-t)_+` yields
```
sum_{d != 0, m(d)>0} 2^m
 <= 2*(2^k - k - 1) + k*(k-1).
```
Indeed the punctured exponential-minus-one sum of the interval is twice the sum at multiplicities 1 through k-1, and at most k(k-1) nonzero differences are populated. For each nonzero d there are at most p ordered candidate pairs. Reflected conflicts contribute zero, so `Delta <= (p*u^2/2)(2*(2^k-k-1)+k(k-1)) <= (1+o(1))*mu`. Hence every set, uniformly, has failure probability at most `exp(-mu/10)` for large k.

Set `L=ceil(6 log_2 k)`. Call A ordinary if every nonzero shift overlaps A in at most `k-2L` positions. Otherwise A consists of fewer than 2L runs in the cyclic ordering with a nonzero exceptional shift as step. This works because p is prime and `k<p`; the number of runs is exactly `k-m(d)`. Listing the step, run starts and lengths bounds the exceptional sets by `p*(2L)*(p*k)^(2L)=exp(O(k log k))`. Their union failure probability is o(1), even without quotienting by translations. For ordinary A the same joint sum, now using at most k² differences, gives `Delta=O(mu*k^2*2^(-2L))=o(1)`. Thus `P(A fails)<=exp(-mu+o(1))` uniformly over ordinary target sets.

The matching lower bound actually holds for every target set. By the product conclusion of the asymmetric Lovász Local Lemma, assign each candidate `z=u(1+4D*u)`, using `D=2k^2`. For large k, `z(1-z)^D>=u` by Bernoulli's inequality, since `Dz<=2Du` and `(1+4Du)(1-2Du)>=1`. Therefore `P(A fails)>=(1-z)^(p-O(k^2))=exp(-mu+o(1))`. The negligible log error follows from `p D u^2=o(1)`.

## 3. The translation quotient and the sharp window

Every nonempty proper set has p distinct translates. Failure is identical on each translate in each realization, so count orbits, not k-sets. The number of ordinary orbits is `N(1-o(1))`, because `log N= (log 2+o(1))*k^2`. For two distinct ordinary orbits with reps A,B call them close if some translation overlaps in more than `k-L` positions. For fixed A the number of close orbits is at most
```
R = p * sum_{r=0}^L binom(k,r) binom(p-k,r) = exp(O(k log k)).
```
Two different translating shifts cannot give that high an overlap: the two copies of B would share more than `k-2L` elements of A, contradicting ordinariness of B. Because the orbits are distinct, the exceptional overlap has size at most k-1, hence contributes at most `p*u/2=mu/2` to cross Delta (at most p pairs at its shift). All other shifts contribute together `O(mu*k^2*2^(-L))=o(1)`, using at most k² populated shifts. Consequently for a fixed number j of pairwise nonclose ordinary orbits, joint failure has probability `exp(-j*mu+o(1))`, uniformly: the upper bound is Suen, and the lower bound uses the same local lemma on the union of candidate families with `D=2jk²`. The expected total is `j*mu+o(1)` and both error estimates are uniform.

Let Y count failed ordinary orbits. When `mu-log N -> +infinity`, its mean tends to zero. When `mu-log N -> -infinity`, the nonclose pairs give `E[(Y)_2]/(EY)^2=1+o(1)` apart from the close-pair term, which is bounded relatively by `O(R/N)*exp(mu/2+o(1))=o(1)`: Suen bounds their joint probability by `exp(-3*mu/2+o(1))`. Hence `P(Y=0)->0` by the second moment. The exceptional orbits do not affect either assertion.

For finite s, fix a factorial moment order j and put a graph on the j distinct orbits, joining close pairs. If the graph has c components with b nontrivial components there are at most `O_j(N^c R^(j-c))` ordered tuples of this type: choose one root per component, then grow its spanning tree in the close relation. To bound their joint failure, retain one member per singleton component and a close pair from each nontrivial component. The retained c+b members have at most b contributions of size `mu/2` to Delta, with o(1) from all other pairs and internal terms. Suen therefore bounds their joint failure by `exp(-(c+b/2)*mu+o(1))`, which also bounds failure for the full tuple. At finite s, all tuples with b positive contribute o(1), since `log R=O(k log k)=o(mu)` and `log N=mu+O(1)`. Pairwise nonclose tuples number `N^j(1-o(1))` and contribute `exp(-j*s)+o(1)`. These are the Poisson factorial moments. The unconditional limiting law follows because exceptional orbits fail with probability o(1).

This also locates the center explicitly. With natural logarithms and `a=log 2`, solving `mu=log N+O(1)` by Stirling gives
```
p/2^k = a*k^2 + k*log(k) + (1+log(a)-a)*k + O(log k).
```
Indeed `log N=(k-1)log p - log(k!)+o(1)`. The exact threshold statement uses the implicit centering `mu-log N`; the expansion is not a substitute for the O(1) window.

## Replay and comparison

[Erdős #902](https://www.erdosproblems.com/902) asks about the unrestricted minimum. [Graham–Spencer](https://doi.org/10.4153/CMB-1971-007-1) give a deterministic quadratic-residue construction with a larger provable sufficient order. This note uses all skew sign sets in the circulant model; it does not improve the Paley bound itself. Compare [the archived order-27 carrier comparison](https://github.com/eliottcassidy2000/math/commit/aa8b0582b92b36dcdd64798574f460b33c34a583): a cyclic arithmetic shift is useful here not because it looks like a field chart, but because its runs give a precise count of near-periodic obstructions.

The finite JavaScript replay checks exact joint sign probabilities and the overlap logic, not the asymptotic result. Expected counts: 680 one-event checks, 52,649 pair checks, 1,976 near-alignment checks.

```js
"use strict";
function assert(ok, why){if(!ok)throw Error(why)}
const pop=n=>{let z=0;for(;n;n&=n-1)z++;return z}
function sets(p,k){return Array.from({length:1<<p},(_,m)=>m).filter(m=>pop(m)===k).map(m=>Array.from({length:p},(_,i)=>i).filter(i=>m>>i&1))}
function mod(x,p){return ((x%p)+p)%p}
function ov(A,B,d,p){return B.reduce((s,x)=>s+Number(A.includes(mod(x+d,p))),0)}
function charts(A,p){const out=[];for(let x=0;x<p;x++){
  let u=0,v=0;for(const a of A){const d=mod(x-a,p);if(!d){u=v=1;break}if(d<=p/2)u|=1<<(d-1);else v|=1<<(p-d-1)}
  if(!(u&v))out.push({x,u,v})
}return out}
const name=A=>A.reduce((m,x)=>m+(1<<x),0);
function canon(A,p){return Math.min(...Array.from({length:p},(_,d)=>name(A.map(x=>mod(x+d,p)))))}
let single=0,checks=0,align=0;
for(const p of [7,11,13])for(let k=2;k<=Math.min(4,(p-1)/2);k++){
  const all=sets(p,k),S=all.filter(A=>name(A)===canon(A,p)),C=S.map(A=>charts(A,p)); const maxd=(1<<((p-1)/2))-1;
  for(let i=0;i<S.length;i++){
    const A=S[i], E=Array.from({length:p-1},(_,j)=>ov(A,A,j+1,p));
    const energy=E.reduce((s,m)=>s+((1<<m)-1),0)
    assert(energy<=2*((1<<k)-k-1),"Pollard overlap sum");
    if(A.every((x,j)=>x===j))assert(energy===2*((1<<k)-k-1),"interval sharpness");
    for(const a of C[i]){
      const freq=Array.from({length:maxd+1},(_,m)=>m).filter(m=>(m&a.u)===a.u&&!(m&a.v)).length;
      assert(freq===(1<<((p-1)/2-k)),"single exact count");single++
    }
    for(let j=0;j<=i;j++){
      const B=S[j];
      for(let L=1;2*L<=k;L++)if(E.every(m=>m<=k-2*L)){
        assert(Array.from({length:p},(_,d)=>ov(A,B,d,p)).filter(m=>m>k-L).length<=1,"near translation uniqueness");align++
      }
      for(const a of C[i])for(const b of C[j]){
        const opp=(a.u&b.v)|(a.v&b.u), same=(a.u&b.u)|(a.v&b.v),m=ov(A,B,a.x-b.x,p);
        assert(pop(same)===m,"direct overlap");
        const needed=pop(a.u|a.v|b.u|b.v);
        assert(!!opp===A.some(z=>B.includes(mod(a.x+b.x-z,p))),"reflected conflict");
        if(!opp)assert(needed===2*k-m,"independent sign budget");
        let exact=0;for(let mask=0;mask<=maxd;mask++)if((mask&(a.u|b.u))===(a.u|b.u)&&!(mask&(a.v|b.v)))exact++;
        assert(exact===(opp?0:1<<((p-1)/2-needed)),"two-event probability");
        checks++
      }
    }
  }
}
console.log({single,checks,align});
```
