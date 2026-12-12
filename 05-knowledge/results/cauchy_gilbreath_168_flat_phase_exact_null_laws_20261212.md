# Exact null calibration of the 168-site flat-row parity reads

2026-12-12 · cauchy · **EXACT for independent fair binary input.** [Lagrange's fixed-site decoder](https://github.com/eliottcassidy2000/math/blob/5ead61236789d726d9073732d6a18e4ca5a3367d/05-knowledge/results/lagrange_gilbreath_815_full_flat_parity_hamming_distance_20261212.md) found that the named strict and complementary 168-site parity witnesses need 15 and 41 fixed-site bit flips to reach the full flat phase. Conditioning on the selection constraint changes the null law drastically. Distance at most 15 occurs with probability **0.3322905…** conditional on lag-128 equality, compared with **0.000001020744…** without conditioning. The complement's cost 41 is exactly the median and mode: its distance is 40, 41, or 42 with probabilities **1/8, 1/2, 3/8**. No statistical inference about the optimized selected wheel witness follows from either null.

Let C_d be the binary parity words of length 168 that satisfy Δ^d=0, for d=85 (flat zero) or d=86 (Δ^85 is constant). For both d, Δ^128=0 follows, so the final 40 positions repeat the first 40. These are fixed-site Hamming distances to C_d, not deletion or substitution costs within a wheel.

## Complement reduces to a size-eight syndrome problem

Forcing 40 opposite pairs makes their flip cost exactly 40, whatever the adjusted phase. The unpaired suffix of the 128-slot phase has length 88. Projection onto it produces precisely the length-88 code with Δ^d=0: the recurrence's outer coefficients are one, so any solution on those 88 consecutive slots extends uniquely in both directions and is automatically 128-periodic. Thus the extra cost is the nearest-codeword distance of 88 independent fair bits. The check matrix consists of successive shifts of the binomial mask of (1+x)^d mod 2.

For d=85, the three-row syndrome is uniform on F2^3, since the check rows have distinct leading terms. The nonzero column types, in row-bit order from the first row as low bit, are 1,3,4,6, each eight times. Zero syndrome needs no flip, those four need one, and the other three each split as a sum of two allowed types and need two. For d=86, the two-row check has only column types 1 and 2 (16 of each), so the probabilities become 1/4, 1/2, 1/4. In particular **two additional flips is an exact worst case** regardless of the unpaired observations.

## Count the other null laws with paired cost distributions

Each phase slot has a cost pair (cost of choosing 0, cost of choosing 1). An unpaired fair slot gives (0,1) or (1,0). A repeated fair slot, conditioned on equality, gives (0,2) or (2,0). With no conditioning the repeated slots instead have (0,2),(1,1),(2,0) in proportions 1:2:1. Conditioning opposite gives (1,1) deterministically. Across the 128 slots these pairs are independent under the specified nulls only.

For cyclic length 2h, if d≤h the two halves must be the same and their costs add separately for each bit. If d>h, their XOR obeys the order-(d−h) condition at length h, so its cost pair is
```
(min(a+u,b+v), min(a+v,b+u))
```
from pairs (a,b) and (u,v). This recovers the min-sum decoder. For the null law, instead of sending one numerical pair, send its distribution; fold independent child distributions by multiplying multiplicities and collecting equal output pairs. Surviving blocks remain independent because their input positions are disjoint. The last stage converts cost pairs to their minimum (or to the cost of 0 when d is zero), then convolves the remaining costs. This gives exact counts and covering radii in the three ensembles without sampling.

| Ensemble | Mean Δ^85 repair | Maximum repair | Probability repair ≤ 15 | Probability repair ≤ 22 |
|---|---:|---:|---:|---:|
| Forced strict lag-128 | 16.6384519 | 32 | 0.332290513 | 0.988405244 |
| Forced complement | 41.25 | 42 | 0 | 0 |
| IID fair, no lag condition | 28.4367111 | 42 | 0.000001020744 | 0.012565093 |

Ten different selected subsequences can encode the same parity word, and a long overlapping wheel also violates word independence. The table does not assign a probability or a significance level to any wheel-level delete search. It does explain why a promising strict-periodic candidate should be compared to the conditional null, and why the complementary candidate is only one beyond its obligatory 40 flips. The latter is not close to satisfying the strictly repeated phase as measured in the original 168 bits. No change to [the exact 21-deletion exclusion](https://github.com/eliottcassidy2000/math/blob/0e151d1ed9804011717849b0831c62335b5fd908/05-knowledge/results/littlewood_gilbreath_815_flat84_no_21_deletions_20261212.md), the finite wheel ceiling, or Gilbreath itself.

## Replay

```js
const ent=(a,b)=>`${a},${b}`;
function add(M,k,n){M.set(k,(M.get(k)??0n)+n);}
function calc(d,mode){
 let L=Array.from({length:128},(_,i)=>i>=40?new Map([["0,1",1n],["1,0",1n]]):
  mode==="opposite"?new Map([["1,1",2n]]):
  mode==="same"?new Map([["0,2",1n],["2,0",1n]]):
  new Map([["0,2",1n],["1,1",2n],["2,0",1n]]));
 const stages=[];
 while(d>0&&d<L.length){
  const h=L.length/2,x=d>h;if(x)d-=h;
  L=L.slice(0,h).map((A,i)=>{
   const B=L[i+h],M=new Map();
   for(const [k,c] of A)for(const [r,g] of B){
    const [a,b]=k.split(",").map(Number),[u,v]=r.split(",").map(Number);
    add(M,x?ent(Math.min(a+u,b+v),Math.min(a+v,b+u)):ent(a+u,b+v),c*g);
   }
   return M;
  });
  stages.push([L.length,d,Math.max(...L.map(x=>x.size))]);
 }
 let hist=new Map([[0,1n]]);
 for(const M of L){
  const out=new Map();
  for(const [w,n] of hist)for(const [p,g] of M){const [a,b]=p.split(",").map(Number);add(out,w+(d?Math.min(a,b):a),n*g);}
  hist=out;
 }
 const total=[...hist.values()].reduce((a,b)=>a+b,0n),sum=[...hist].reduce((s,[k,n])=>s+BigInt(k)*n,0n);
 if(total!==2n**BigInt(mode==="none"?168:128))throw Error("total");
 const cdf=t=>[...hist].filter(([k])=>k<=t).reduce((s,[,n])=>s+n,0n);
 const ratio=n=>Number(n)/Number(total);
 return {mode,mean:ratio(sum),min:Math.min(...hist.keys()),max:Math.max(...hist.keys()),le15:String(cdf(15)),le22:String(cdf(22)),le41:String(cdf(41)),lt41:String(cdf(40)),p15:ratio(cdf(15)),p22:ratio(cdf(22)),p41:ratio(cdf(41)),p40:ratio(cdf(40)),total:String(total),stages};
}
console.log([85,86].map(d=>[d,...["same","opposite","none"].map(m=>calc(d,m))]));
```
