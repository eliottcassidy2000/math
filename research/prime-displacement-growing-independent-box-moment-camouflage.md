# An independently controllable growing displacement box with common residue moments

**Theorem (synthetic tapes).** Let stages start at b_j, of length ceil(log² b_j). Put K=floor(sqrt(log log b_j)), L=lcm(1,...,K), D=floor(K/2), and R=floor((log_2 log b_j)/4). For every sufficiently late stage there is a family of marked subsets having common exact unit-class power sums of every degree 0,...,R modulo L. Their displacement counts at 2,4,...,2D range independently over integer intervals [0,C E_d], where E_d is the number of unit residue pairs (a,a+d) and C=(1-o(1))m/(2D) for the usual quota m≈log b_j/phi(L). All resulting infinite tapes have O_q(log X) fixed-modulus prefix discrepancy. The family can independently suppress or make abundant any fixed finite collection of these displacements. Even the *number of tested displacements and moment orders* grows, though a given displacement is covered only once it enters the bank.

This combines [Nemenyi's fixed finite first-order box](https://github.com/eliottcassidy2000/translations/blob/7a54f74039be4a48c5764028caf0adf58c43b366/twin-primes/independent-finite-gap-box-with-equal-grh-histograms.md) with the [single-displacement Prouhet construction](twin-displacement-camouflage-growing-prouhet-orders.md). The claims concern synthetic tapes, not independence or implication for actual primes.

## Local capacity, including every intermediate integer

Write S=2D, B=2^R, h=floor(m/(2DB)); eventually h>R. For each shift d in the bank and every admissible residue edge (a,a+d), reserve h packets. One packet uses 2B arithmetic positions n_i=n_0+iL with n_0≡a (mod L), and corresponding right positions n_i+d. Let A and A' be the two Thue–Morse parity halves, each containing B indices and having the same power sums through degree R by the standard generating product ∏_{s=0}^R(1-z^(2^s)). Right marks occupy either A or A', independently. Left marks are a *fixed* subset of A of size l. The packet contributes either l displacement-d pairs or zero. Its two modes have identical residue power sums through R, including across the wrap a+d≥L.

Take h−R packets with l=B and R packets with sizes l=1,2,4,...,B/2. The latter realize every remainder in [0,B−1]; full packets give any multiple of B from zero to (h−R)B. The entire integer interval [0,C] follows, with C=(h−R)B+B−1. Right quota per edge is hB, left at most hB. Each residue occurs as an endpoint of at most two edges per shift. Thus the total quota spent in any class is at most 2D hB≤m, exactly the same in all modes. Also D R B/m→0, giving C~m/(2D). Summing the interval over all E_d edges gives [0,C E_d], independently for every d.

## Isolation and simultaneous completion

Eventually L>2S: L includes the largest powers of 2 and 3 below K, so L≥K²/6. Within any packet the only distinct positions at distance ≤S are matching indices at displacement d. Put the packets into disjoint slabs separated by S blank sites, with seals of at least S sites at stage ends. Aligning a packet to n_0 costs less than L sites. There are at most D phi(L) h packets and each costs O(BL+S) sites. The total prefix spent is O(phi(L)mL)=O(log b_j · L)=o(log² b_j), since L≤K^K=(log b_j)^o(1).

In the common suffix, top up all unit quotas using identical marks in all modes. Keep the suffix separated from the packet region by S blank sites. Fill each residue class greedily with no pair at any distance ≤S: at most (2S+1)m candidate sites of that class are forbidden, since each test displacement reads one residue class, and each such class has at most m marks. Available sites per class are asymptotic to log² b_j/L. The ratio of the forbidden bound to this availability is O(S K/log b_j)=o(1) by L/phi(L)≤K. This works in all modes. No pair at these distances crosses regions or stages once the shift enters the bank. All odd shifts at most S have zero pairs as well because all marked integers are odd.

Use m=floor(A(b_{j+1})/phi(L))−floor(A(b_j)/phi(L)), A(x)=∫_3^x dt/log t, as in the [exact histogram construction](dirichlet-grh-twin-displacement-exact-stage-separation.md). Completed-stage rounding telescopes on runs of common L; the final partial stage has O(log X) marks and baseline mass. This gives O_q(log X) for every fixed q, including q=1. Common moments project to every fixed modulus eventually; for any fixed polynomial kernel, previously completed late stages contribute identically to its convolution. For each d in the bank E_d/phi(L)≥1/(K−1), by the product over p≥3 of (p−2)/(p−1), with factors set to one when p|d. Thus maximizing the d-coordinate costs no first-order discrepancy and produces ≫log b_j/(D K) pairs in one stage. Joining maximal stages gives at least X/(log X)^(1+o(1)) such pairs up to X, and minimizing gives no further pairs after the shift enters the bank. Choices can vary arbitrarily over stages. As before, exact at-every-time labeled marked values invert to the tape; these results are obstructions for selected summaries, not for the full inverse.

## Three old archive tests

- [Staircase adjacent powers](staircase-power-balances-dyadic-exclusion-and-parity-covers.md): there the contiguous longer-first blocks forbid the balance; here digit parity supplies noncontiguous masks. A degree-R equality alone cannot transfer the staircase obstruction.
- [Gilbreath guard switches](gilbreath-gap20-two-guard-coordinate-dictionary.md): the two guards share a coordination constraint (different primes). Here a common residue quota and a physical separation budget replace it; sharing a residue is harmless after spending at most 2D allocations.
- [Moser layered slabs](../01-canon/theorems/THM-408-moser-layered-slabs-have-unit-spines.md): that construction installs unit bridges between prescribed layers. The present one-dimensional distance graph uses the complementary operation: guard width S deletes all bridges through length S while preserving the chosen read inside each tile. Neither statement transfers a unit-distance coloring conclusion.

## Finite replay

Modulus 30, moment order 2, three shifts, common quota 72. The test includes both corners and every coordinate value with the other coordinates tested at varied extreme choices.

```js
const assert=b=>{if(!b)throw Error('failed')};
const L=30,S=6,R=2,B=2**R,h=3,m=72,gaps=[2,4,6];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const units=Array.from({length:L},(_,a)=>a).filter(a=>gcd(a,L)===1);
const A=[],C=[];for(let i=0;i<2*B;i++) (i.toString(2).replaceAll('0','').length%2?C:A).push(i);
const edges=[];let cursor=1;
for(const d of gaps)for(const a of units)if(gcd(a+d,L)===1){
 const packets=[];for(const l of [B,1,2]){
   const n=cursor+(a-cursor%L+L)%L;
   packets.push({l,n});cursor=n+(2*B-1)*L+d+S+1;
 }
 edges.push({d,packets});
}
const cap=d=>7*edges.filter(e=>e.d===d).length;
function render(targets){
 const P=new Set(),t=Object.fromEntries(gaps.map((d,i)=>[d,targets[i]]));
 for(const {d,packets} of edges){
   const k=Math.min(t[d],7);t[d]-=k;
   packets.forEach(({l,n},i)=>{
     const on=i===0?k>=B:((k%B)&l)>0;
     for(const x of A.slice(0,l)) P.add(n+x*L);
     for(const x of (on?A:C)) P.add(n+x*L+d);
   });
 }
 return P;
}
const empty=render([0,0,0]);
const fill=new Set();
for(const a of units){
 let count=[...empty].filter(x=>x%L===a).length;
 for(let n=cursor+S+1+(a-(cursor+S+1)%L+L)%L;count<m;n+=L){
  if(Array.from({length:2*S+1},(_,i)=>n+i-S).every(x=>!fill.has(x))){fill.add(n);count++;}
 }
}
const sig=P=>units.flatMap(a=>Array.from({length:R+1},(_,r)=>[...P].filter(x=>x%L===a).reduce((s,x)=>s+BigInt(x)**BigInt(r),0n)));
const base=sig(new Set([...empty,...fill]));let checks=0;
const tests=[[0,0,0],gaps.map(cap),...gaps.flatMap((d,i)=>Array.from({length:cap(d)+1},(_,t)=>gaps.map((e,j)=>i===j?t:(i+t+j)%2?cap(e):0)))];
for(const ts of tests){
 const P=new Set([...render(ts),...fill]),v=sig(P);
 assert(v.every((x,i)=>x===base[i]));assert(P.size===m*units.length);
 for(let s=1;s<=S;s++){assert([...P].filter(x=>P.has(x+s)).length===(ts[gaps.indexOf(s)]??0));checks++;}
}
console.log({tests:tests.length,checks,box:gaps.map(cap)});
```
