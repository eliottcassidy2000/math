# Adaptive two-contact recovery with only constant overhead

[Gauss's bank reuse](https://github.com/eliottcassidy2000/math/commit/c41552aa9111869224b2988705f389b18d398ee0) attains the optimal leading detection rate for full adaptive recovery, with O(log n) extra reads. At two contacts that logarithm can be removed **for every clean binary stencil**, and **with fixed lies or erasures whenever the integer multicover at d=s+1 scales linearly from the one-hit cover**. This includes every Pascal stencil and every singleton inverse motif. The mechanism is a marked matching that exposes endpoints, not a better binary search.

## Intervals have bounded lists under doubling

Take 2m sites on a line, m odd, and query x_i XOR x_(m+(2i mod m)), i=0,…,m−1. The unknown set of ones is an interval, possibly empty. There are at most a constant number of compatible intervals, independent of m; decode as follows.

If all ones lie in one half, the matching outputs reveal that half after either no permutation or undoing doubling. There is at most one such nonempty candidate for each half. A crossing interval consists of a left suffix starting at a and a right prefix of length b>0. On indices i its permuted right prefix is the indicator of 2i mod m<b. For 2≤b≤m−2, write m=2h+1. It has three distinct interior transitions at ceil(b/2), h+1, ceil((m+b)/2). The left suffix can cancel at most one, so at least one of the two b-dependent transitions is still visible. Each visible transition t supplies at most four b candidates, from solving either ceil equation. The observed word has at most four transitions. Include special b=1,m−1,m directly; for each b, the left suffix is then forced or inconsistent. This gives at most 22 candidates counting empty; the replay found at most four but that sharper bound is not claimed. Comparing candidate words at a differing raw bit narrows the list by at least one each time. A rail of arbitrary length can leave at most three last sites for direct reads to obtain length 2m with m odd. This restriction does not change the fact that its prefix is an interval.

Compare ordinary antipodal pairing without doubling: every interval of length m on the 2m-cycle gives an all-one response, so a whole one-parameter family can remain indistinguishable. The changed wiring removes that obstruction while retaining the same number of paired sites.

## Stencils, suffix branching, and the exact rate

Use the notation P, T, B and ρ_d of the [multicover theorem](https://github.com/eliottcassidy2000/math/commit/57ac1e5f1f25e8ebee56741b8604ddb541e20ed9). The bounds below are for fixed P and noise budgets.

First verify the final 2T raw bits. If any is nonzero, use the stride-bisection lemma in Gauss's proof to find a true contact using O(log n) queries, then subtract its known impulse. Recover the at-most-one-contact remainder in O(log n) using [Hadamard's suffix phase search](https://github.com/eliottcassidy2000/math/commit/362e325a8ed225829e3b055090a60991e385c3a6). This is an entirely separate adaptive branch. It does **not add** a logarithmic term to the expensive branch.

If the suffix is zero, the candidate is either zero or a compact two-contact train with separation a positive multiple of T. Choose a periodic one-hit cover of minimum density ρ_1. Split its marked raw coordinates by their phase modulo T. The selected subsequence of each phase sees either an empty word or one interval of ones. Apply the doubling list-decoder in each phase. This costs ρ_1 n/2+O_P(1) queries and completely recovers the selected bits. If nonzero, let u and v be the first and last selected ones across all phases. The very first and last full inverse pulses are hit, so the two true contact positions lie in [u−T+1,u] and [v+1,v+T]. There are at most T² candidates, and at most T²−1 raw pins separate them. If no selected one survives, the hitting property already certifies zero. The O(log n) warm-suffix branch is cheaper than the linear branch for large n. Thus clean adaptive full recovery at two contacts costs ρ_1 n/2+O_P(1), sharp by the detection lower bound.

With s lies, ask each paired query s+1 times without erasures, repairing any visible erasures immediately. A unanimous answer is correct, while at most s batches can disagree; verify those by fresh majority. The number of extra reads beyond repetitions is bounded. Other suffix or list-verification reads can also be made robust by majority. This gives optimum adaptive full recovery (s+1)ρ_1 n/2+O_(P,s,e)(1) whenever ρ_(s+1)=(s+1)ρ_1, since the all-zero lower bound is ρ_(s+1)n/2. In particular, for Pascal stencils and singleton inverse pulses the translate cover tiles so the equality holds. For a non-tiling motif with strict multicover savings this construction need not achieve the noisy optimum: Gauss's O(log n) overhead remains available at that smaller leading rate.

No assertion is made about fixed full two-contact recovery, higher contact budgets, or the contact sequence of actual prime gaps.

## Exhaustive check of interval lists

Checks 90,458 intervals on paired rails of odd half-length 3–63, verifying both inclusion and that all returned candidates give the identical answer vector.

```js
function decode(y,m){
 const record=new Map(), put=(l,r)=>{if(l===r){l=0;r=0;}record.set(l+","+r,[l,r]);};
 const tryHalf=(bits,off)=>{const a=bits.indexOf(1),b=bits.lastIndexOf(1);
 if(a<0){put(0,0);return;}if(bits.slice(a,b+1).every(Boolean))put(off+a,off+b+1);};
 tryHalf(y,0);
 const right=Array(m);for(let i=0;i<m;i++)right[(2*i)%m]=y[i];
 tryHalf(right,m);
 const B=new Set([1,m-1,m]);
 for(let t=1;t<m;t++)if(y[t]!==y[t-1])for(const x of [2*t-1,2*t,2*t-m-1,2*t-m])if(x>=1&&x<=m)B.add(x);
 for(const b of B){
  const z=y.map((u,i)=>u^Number((2*i)%m<b)),a=z.indexOf(1);
  if(a>=0&&z.slice(a).every(Boolean))put(a,m+b);
 }
 return [...record.values()];
}
let checks=0,maxList=0;
for(let m=3;m<=63;m+=2){
 for(let a=0;a<=2*m;a++)for(let b=a;b<=2*m;b++){
  const inX=i=>Number(a<=i&&i<b);
  const y=Array.from({length:m},(_,i)=>inX(i)^inX(m+(2*i)%m));
  const c=decode(y,m);
  if(a===b?!c.some(([l,r])=>l===r):!c.some(([l,r])=>l===a&&r===b))throw Error(JSON.stringify({m,a,b,y,c}));
  for(const [l,r] of c)if(y.some((v,i)=>v!==(Number(l<=i&&i<r)^Number(l<=m+(2*i)%m&&m+(2*i)%m<r))))throw Error("spurious");
  maxList=Math.max(maxList,c.length);checks++;
 }
}
console.log({checks,maxList});
```
