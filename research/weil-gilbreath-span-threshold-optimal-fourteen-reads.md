# The span-threshold read minimum is fourteen

**Finite exact:** Use the same oriented cap-ten inverse problem, wheel 3,5,7, and noiseless third-row queries. Supply just one trusted bit asserting **span ≥292**. The smallest bank that recognizes the two reference tapes has **14** reads. One such bank is `1,3,4,8,10,15,16,18,25,27,36,37,38,42` (zero-based). The exact span costs [12 reads](https://github.com/eliottcassidy2000/math/blob/8f84ad8018f559d4b8f2bfe6f9f7ebff6bac1f0c/research/weil-gilbreath-trusted-span-optimal-twelve-row-reads.md); no span costs [15 reads](https://github.com/eliottcassidy2000/math/blob/ea4f26387c0e41ac39b14646833f02797cb0d1b5/research/weil-gilbreath-cap-ten-minimum-fifteen-row-reads.md). Thus on this wheel the bit buys exactly one read, and knowing its exact value buys two further reads. The [eight optimal exact-span banks](https://github.com/eliottcassidy2000/math/blob/d9258d2aa0a7a0de93cbe6f08f0e4ff100f3cf8a/research/weil-gilbreath-all-eight-optimal-trusted-span-banks.md) do not extend to an optimum threshold bank by only one read; the optimal threshold bank below need not contain one of them.

The lower bound is certified by 28 mismatch sets, each with a nonreference witness of span at least 292. Any feasible bank must meet every set. Branching on an unhit set rules out size 13. For the upper bound, searching the prefix automaton after pinning the 14 entries gives no mismatching tape of allowed span. With all 43 entries pinned the two reference tapes are the only possibilities by [Littlewood's full inverse result](https://github.com/eliottcassidy2000/math/blob/d544edc6d4e70baf7eaf049e96fd24b5d71ae49d/research/littlewood-gilbreath-row-three-inverse-wheel-seven.md). Thus the bank forces exactly those two tapes, with no implicit upper span restriction. The [noiseless accepting-path argument](https://github.com/eliottcassidy2000/math/blob/6b630148a4e92c2542c8a90390018fbfedcce6f5/research/erdos-gilbreath-sparse-row-pin-bracket.md) gives the same worst-case bound with feedback.

## Three comparisons

- The [19-wheel threshold result](https://github.com/eliottcassidy2000/math/blob/c5ffb5c51e08a9aafb1d6db9c366bf2621492c0c/research/gilbreath-frontier-one-bit-span-and-noisy-endpoint.md) uses much more of the row: substituting its exact-span behavior for sparse banks on the 7-wheel overstates the reach of the bit.
- The [rotation-cut routing example](https://github.com/eliottcassidy2000/math/blob/4d8e7c625e631e66548dd3eed061425203b84c34/research/littlewood-gilbreath-optimal-pin-bank-reconfiguration-cubes.md) separates legal endpoints from paths of legal read sets; likewise an optimal threshold set is not obtained just by extending an optimal exact-span set trivially.
- The [shared marked-denominator budgets](https://github.com/eliottcassidy2000/math/blob/81446640e3b52a5382244c0a6b4262bd4eb6d18c/research/shannon-pollock-vieta-denominator-stern-brocot.md) are an example where the pattern of constraints, not the marginal cost alone, controls feasibility. Here each mismatch set is retained as a whole; neither set sizes nor per-address counts determine the covering budget.

No assertion about which admissible tapes occur on actual consecutive primes is made.

## Standalone certificate replay

```js
const W=[3,3,3,2,1,1,0,0,0,0,1,1,2,1,0,0,0,0,1,0,0,0,0,3,3,3,3,3,3,0,0,3,3,3,3,0,3,3,0,0,0,0,3], B=[1,3,4,8,10,15,16,18,25,27,36,37,38,42];
const E=[[10],[3],[42],[1,2],[8,12],[14,18],[15,19],[16,18],[12,16],[27,28,30],[31,37,39],[31,37,41],[4,7,9],[7,8,9],[34,36,37],[38,39,41],[6,16,23,24],[23,24,25,26],[25,26,29,30],[32,33,34,35,36],[6,16,20,24,25,26,27,29],[21,22,23,25,26,27,28,35,37,39,40,41],[2,4,6,11,13,14,16,22,23,25,26,27,28,35,37,38,40],[2,4,6,11,13,14,16,22,23,25,26,27,28,31,32,33,34],[2,4,6,11,13,14,16,17,20,22,23,25,26,27,28,29,31,35],[0,1,6,8,11,13,14,16,22,23,25,26,27,28,35,37,38,40],[0,1,6,8,11,13,14,16,22,23,25,26,27,28,31,32,33,34],[0,1,6,8,11,13,14,16,17,20,22,23,25,26,27,28,29,31,35]];
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const T=Array.from({length:216},(_,t)=>Array.from({length:6},(_,x)=>D(D(D([t/36|0,(t/6|0)%6,t%6,x])))[0]));
const bit=x=>1n<<BigInt(x), mask=h=>h.reduce((m,x)=>m|bit(x),0n), all=mask(W.map((_,i)=>i));
function bad(M){
 const q=W.map((_,i)=>!!(M&bit(i))), dead=Array.from({length:47},()=>new Set);
 function f(l,s,t,a,b,c,e){
  if(l===46)return e;
  const key=((((s*216+t)*8+a)*32+b)*128+c)*2+(+e);
  if(dead[l].has(key))return false;
  for(let x=1;x<=5;x++){
   const m=l>=3&&T[t][x]!==W[l-3];
   if(m&&q[l-3])continue;
   const z=s+2*x,r=45-l;
   if(z+10*r<292)continue;
   const u=a|1<<(z%3),v=b|1<<(z%5),w=c|1<<(z%7);
   if(u===7||v===31||w===127)continue;
   if(f(l+1,z,(6*t+x)%216,u,v,w,e||m))return true;
  }
  dead[l].add(key);return false;
 }
 return f(0,0,0,1,1,1,false);
}
function cover(F,b){
 if(!F.length)return true;if(!b)return false;
 const e=F.reduce((a,x)=>x.length<a.length?x:a);
 return e.some(x=>cover(F.filter(f=>!f.includes(x)),b-1));
}
if(E.some(e=>!bad(all^mask(e))))throw Error("missing mismatch witness");
if(cover(E,13)||bad(mask(B)))throw Error("incorrect minimum");
```
