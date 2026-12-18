# Exact periodic-drive extremum at locked heights, and a cut decoder

Consider the binary-neighbor strip of width m+1, where m is a power of two, initial left height M≥2, and a nonzero P-periodic binary right boundary w. Its least period is allowed to divide P. Put g=gcd(P,m), L=P/g, B=m/g, and n=M−1. Optimize the first binary-entry time over both boundary and initial binary sites. Then:

- If L≥2 and 2B divides n, the exact latest crossing time is **Pn**.
- If L=1 and B divides n, the exact latest time is **2Pn**.
- At arbitrary heights the finite optimization is exactly a bipartite cut problem for an even-parity active class, and a balanced-count penalty plus a signed cut for an odd-parity class. The cut is over the drive itself as well as the initial phase.

For example, a width-five strip at M=17 and period dividing three can delay entry to **48** (drive 011), one update later than 110 and 16 later than the constant-one drive. This only concerns synthetic periodic binary drives, not their realization by actual primes.

## Independent stride and locked clocks

By the [arbitrary-drive decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/bf40b40fb9cd87b0170d3f71ccf677e26d342e67/abstract-concepts/gilbreath-dyadic-stride-drive-exact-crossing-decoder.md), the read r before the left update satisfies r(t+m)=r(t)⊕w(t). The first m reads are independent and the n-th one triggers entry. Modulo g, each boundary class affects only its own B stride streams. A global nonzero drive activates at least one such class; for minimizing prefix pulses, every other class may be shut off.

Suppose L≥2 and 2B|n. At H=Pn every stride stream has exactly H/m=Ln/B reads, a whole number of period-L blocks and an even number of them. If the active boundary class has XOR zero over L steps, every one of its B read streams is a nonconstant L-periodic word. It has at least n/B ones in the observed prefix. If the class has XOR one, its next period-L word is the complement of the previous one, so it has exactly Ln/(2B) ones in the prefix, at least n/B. Thus by H there must be n pulses. For equality let r be the indicator of the time class P−1 modulo P and let w(t)=r(t)⊕r(t+m). The two indicator classes at the boundary are distinct since L≥2, and r has its n-th one at update Pn, counting updates from 1.

If L=1, an active class consists of stride streams alternating between zero and one. At H=2Pn each stream has exactly 2n/B reads, giving exactly n/B ones per active stream. For delayed attainment choose the active class P−1 modulo P, and on its B streams choose the initial read zero. In chronological order, reads within that class alternate in blocks of B zeros then B ones. Since B|n, its n-th one occurs at update 2Pn.

## Nonlocked heights: optimize over drives via named cuts

Fix H and one active residue class modulo g. Index its P-phases by physical time a modulo P in this class and its B streams by j modulo m in this class. A periodic boundary of even XOR is exactly w(a)=u(a)⊕u(a+m) for a cyclic binary potential u; nonzero w means u is nonconstant (the shift has one orbit on this class). The trace on stream j is
```
r(t) = u(t mod P) XOR v(j).
```
The freely chosen v(j) absorbs the initial read. Put an edge of weight equal to the number of t<H at each occurring pair (a,j). The pulse count is the weight crossing the binary cut with sides labelled by u and v. The minimum with nonconstant u is the cheapest cut separating two phase vertices. Fix one phase vertex and run a minimum cut against each other phase vertex; allowing either orientation gives all nonconstant cuts. No even active class exists when L=1.

For an odd active class, choose once a distinguished wrap edge on its directed cycle a↦a+m. Write w(a)=u(a)⊕u(a+m)⊕1_(wrap edge at a). This parametrizes every odd boundary. In stream j let ε(t) count, modulo two, how many such wraps occurred between its first read and t. Then r(t)=u(a)⊕v(j)⊕ε(t). For a given pair (a,j), let h0 and h1 count even and odd wraps. Its contribution is min(h0,h1) plus a penalty |h0−h1| if the selected u(a)⊕v(j) disagrees with the majority wrap parity. The pair repeats every L steps in the stream, alternating its wrap parity, so this penalty weight is always 0 or 1. This makes the odd problem a constant plus an exact unit-weight signed cut. One can enumerate the smaller side's assignments and choose each bit on the other side independently by majority. Taking the minimum over active classes and the two parity cases gives the exact smallest pulse count at any horizon, and the first horizon at which it reaches n is the exact worst crossing. The distinction between a known drive and an optimized drive is the joint choice of all shared phase vertices.

## Short replay of the locked law

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function g(m,W,H){
 const z=Array(m).fill(0),a=z.slice(),n=z.slice();
 for(let t=0;t<H;t++){let j=t%m;a[j]+=z[j];n[j]++;z[j]^=W[t%W.length];}
 return a.reduce((s,x,j)=>s+Math.min(x,n[j]-x),0);
}
for(const m of [1,2,4,8])for(let P=1;P<=7;P++){
 const s=gcd(P,m),L=P/s,B=m/s;
 for(let h=1;h<=3;h++){
 const n=h*(L===1?B:2*B),H=P*n*(L===1?2:1);
 let best0=Infinity,best1=Infinity;
 for(let x=1;x<1<<P;x++){
  const W=Array.from({length:P},(_,j)=>x>>j&1);
  best0=Math.min(best0,g(m,W,H-1));best1=Math.min(best1,g(m,W,H));
 }
 if(best0!==n-1||best1!==n)throw Error([m,P,n,H,best0,best1].join());
 }
}
if(g(4,[0,1,1],47)!==15||g(4,[0,1,1],48)!==16)throw Error("sharp rotation");
```

The cut reads named shared phases, analogous to the [cycle-routing constraint](https://github.com/eliottcassidy2000/abstract-structures/blob/377fdf4650db1f6c85b15e9a6a7c2a0a33e68bed/abstract-concepts/split-witt-doubling-named-contact-routing-cycle-space.md), but here the defect to minimize is the accumulated count of actual pulses. No unrestricted Gilbreath wall or consecutive-prime proof follows.
