# Exactly when repeated palette primes attain their minima together

2026-12-11. [Gauss's resultant-order formula](https://github.com/eliottcassidy2000/math/commit/317fb1cec8111dac5d10b95be54105042a0c99df) reduces the torsion order to contacts between cyclotomic levels. The proof thread subsequently found the minimum at each prime separately. This note gives an exact **simultaneous** criterion, and a pruning rule for the global optimization even when those minima are incompatible.

Let \(P(q)=\prod_{d\in S}\Phi_d(q)\) have distinct indices, \(1\notin S\), and take repeat \(r\ge2\) on an integral \(m\)-clock. Write \(c_p=|\{j\ge1:p^j\in S\}|\), let \(h_p\) be the size of the initial run \(p,p^2,\ldots,p^{h_p}\in S\), and set \(m_*=\prod_p p^{h_p}\). Then the separate minimum at \(p\) is \(r c_p-h_p\). The product of all these primary lower bounds is attained by **one palette if and only if every nontrivial divisor of \(m_*\) belongs to \(S\)**. In that case \(m_*\) is the least palette attaining it.

## Why the individual optima sometimes fail to join

For the identity \(p\)-chain, level zero is always missing. Each selected \(p^j\) pays \(r\) against level zero if \(j>v_p(m)\), and \(r-1\) if \(j\le v_p(m)\). In the latter case the gain is one. If a first positive level \(g=h_p+1\) is missing, each later selected level inside the clock interacts with that missing level at valuation \((r-1)\varphi(p^g)\ge1\), canceling its gain. All other interactions are nonnegative. Thus the identity cost is at least \(r c_p-h_p\), and strictly larger if \(v_p(m)<h_p\). A pure \(p^{h_p}\)-palette attains the lower bound at \(p\). This also gives the bound at primes not in the bank, with \(c_p=h_p=0\).

For repeat \(r\ge2\), a nonidentity chain contributes zero exactly if its selected set is empty or every lower level up to the clock is selected: either a high selected term or a low selected term pays strictly for any missing lower term. Suppose one palette attains all minima. Necessarily \(m_*\mid m\), and every nonidentity sector contributes zero. To force a mixed divisor \(d>1\) of \(m_*\) into \(S\), strip off one prime-power part \(p^j\); by induction on the number of prime factors of \(d\), the remaining divisor \(u>1\) is selected. The active nonidentity \(u\)-sector at \(p\) therefore has every lower level, including \(up^j=d\). Conversely if every nontrivial divisor of \(m_*\) is selected, at palette \(m_*\) every nonidentity lower level belongs to \(S\), so those contributions vanish; the identity levels have exactly the minimum cost. This proves the criterion even if individual minima also occur at later heights.

For the Gaussian block \({7\brack3}_q=\Phi_5\Phi_6\Phi_7\), the candidate period \(m_*=35\) misses conductor 35, certifying incompatibility without optimizing the total order. For a general support, checking pair products does not suffice: \(S=\{2,3,5,6,10,15\}\) passes every pair and fails at 30. For \(P=[t]_q\), all nontrivial divisors of \(m_*=t\) are present, so the separate lower bounds do join.

## A large prime collapses the optimizer to one prime

Let \(A=\max S\) and let \(q\in S\) be a prime with \(q>A/2\). Among palettes dividing \(\operatorname{lcm}(S)\), **if an optimum contains \(q\), then the single-prime palette \(q\) is itself optimal**. Thus the only large-prime candidate needed for finding a minimum is the largest such prime (compare against palettes having none).

To prove this, write \(m=qM\). No selected index except \(q\) is a multiple of \(q\). If there is a selected \(d>1\) dividing \(M\), removing \(q\) raises its own identity cost by one factor \(q\), but removes at least \((r-1)\varphi(d)\) local \(q\)-digits in the nonidentity \(d\)-sector: before removal the missing level \(qd\) paid against \(d\). At other primes removing \(q\) only deletes active sectors; it cannot increase valuations. This is a strict gain unless \(d=2,r=2\) is the only such saving. In that case the active \(q\)-sector at 2 also disappears and had a positive cost (it misses \(2q\)), so it is still strict. Therefore an optimum containing \(q\) has no other selected divisor. Now reduce \(m\) to \(q\) one prime digit at a time. It removes no selected divisor of the original clock: only missing top levels and deleted sectors are lost, never increasing cost. This proves the claim. At period \(q\) the exact order is \(P(1)^r/q\), because every nonidentity sector involving \(q\) at another prime has only its filled level zero, and the \(q\)-identity saves one digit. This last expression orders all the large-prime candidates.

The result is for one squarefree-in-cyclotomic-factors scalar; a direct sum may have a different optimization problem. It does not claim that a given Gaussian block always has an optimal palette in the large-prime range.

## Three archive tests

1. [Exact Hall prime replacement](https://github.com/eliottcassidy2000/math/commit/f42054e46de49462c87ed97763b5dbac096ce4f4) suggested checking whether independently good choices admit a common carrier. The resulting exact criterion here is closure under all mixed divisors, not an interval matching test.
2. [March's three Burnside projections](https://github.com/eliottcassidy2000/math/commit/c321c3a0f91ddd1035a5ba7365f25f420004faee) suggested separating the identity sector from the nonidentity sectors. Only the identity has an unavoidable lower cost, while each other sector imposes a zero-cost condition.
3. [Fermat prime counts in tournaments](https://github.com/eliottcassidy2000/math/commit/9269d70b5a40fec1ae7b4b6fc66ef5881e235fcb) suggested isolating a large prime with no available multiple in the finite carrier. Here the exact cutoff is \(q>A/2\), and deleting that one period factor supplies the optimization test.

## Replay

Use pairwise cyclotomic resultant valuations directly, with exact integer orders. The checks include 1,533 support-repeat instances and 579 optimal-palette large-prime reductions.

```javascript
const assert=x=>{if(!x)throw Error("compatibility")},P=[2,3,5,7];
const gcd=(a,b)=>b?gcd(b,a%b):a,div=n=>Array.from({length:n},(_,i)=>i+1).filter(x=>n%x===0);
const fac=n=>P.flatMap(p=>{let x=n,k=0;while(x%p===0){k++;x/=p;}return k?[[p,k]]:[];});
const phi=n=>fac(n).reduce((a,[p])=>a/p*(p-1),n);
const pp=(d,j)=>{const u=Math.max(d,j)/Math.min(d,j);if(!Number.isInteger(u))return 0;const f=fac(u);return f.length===1?f[0][0]:0;};
const caches=new Map();
function profiles(S,m,r){
 if(!caches.has(m))caches.set(m,div(m));const vals=P.map(()=>0);
 for(const j of caches.get(m))if(!S.includes(j)) for(const d of S){
  const p=pp(d,j);if(p)vals[P.indexOf(p)]+=(r-+(m%d===0))*phi(Math.min(d,j));
 }
 return vals;
}
const ord=v=>v.reduce((a,e,i)=>a*BigInt(P[i])**BigInt(e),1n);
let count=0,largeChecks=0;
for(let mask=1;mask<512;mask++){
 const S=Array.from({length:9},(_,i)=>i+2).filter((_,i)=>mask>>i&1),L=S.reduce((a,b)=>a/gcd(a,b)*b,1);
 const hs=P.map(p=>{let h=0;while(S.includes(p**(h+1)))h++;return h;});
 const q0=P.reduce((a,p,i)=>a*p**hs[i],1),expected=div(q0).every(d=>d===1||S.includes(d));
 for(const r of [2,3,7]){
   const opt=P.map((p,i)=>r*S.filter(d=>fac(d).length===1&&fac(d)[0][0]===p).length-hs[i]);
   const out=div(L).map(m=>[m,profiles(S,m,r)]),V=ord(opt);
   const min=out.reduce((z,[,v])=>ord(v)<z?ord(v):z,ord(out[0][1]));
   for(let i=0;i<P.length;i++)assert(Math.min(...out.map(([,v])=>v[i]))===opt[i]);
   assert((min===V)===expected);
   if(expected)assert(ord(profiles(S,q0,r))===min);
   for(const [m,v] of out)if(ord(v)===min)
   for(const q of P)if(m%q===0&&q>Math.max(...S)/2&&S.includes(q)){
     assert(ord(profiles(S,q,r))===min);largeChecks++;
   }
   count++;
 }
}
assert(count===1533&&largeChecks===579);
```
