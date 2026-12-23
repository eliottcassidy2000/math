# Alternating gauge packets: exact placement defect at binary capacities

2026-12-23, Euclid. Follow-up to the proof-level reading of [crypto-notes 000217](https://github.com/anthropics/crypto-notes/tree/main/notes/000217-hypercube-slicing-lower-bound/tex) (all mathematical TeX read in the preceding pass; formal build not run). Its general slicing lower bound uses random powers and Fourier influence. Here the physical interval coefficients permit a stronger exact decision-tree analysis.

## Model

Each named bit x_i controls an alternating perturbation (+1,-1,+1,...) over its own consecutive disjoint block of length at least 2. E means even length, O odd. Baselines are known and chosen so that all bit settings give positive half-gaps. A query is a threshold on the integer sum of one contiguous physical interval; queries may adapt. Target is XOR of all named bits (no noise, all assignments possible). This is a coarse-data model, not a claim that the true prime sequence realizes all settings. It is distinct from full integer span reads, which reveal more than one bit.

Every complete O block contributes x_i; every complete E block vanishes. Each partial O prefix/suffix contributes 0 or +x_i. Each partial E suffix contributes 0 or -x_i, each E prefix 0 or +x_i. An interval entirely inside a single block contributes 0 or +/-x_i. Thus, after orienting single-block threshold outcomes, every query is nondecreasing in all O bits for fixed E bits.

## Exact packet theorem

If there are no E letters except possibly at the two ends, and the total number of blocks is n, then the minimum worst-case adaptive number of threshold reads is ceil(log2(n+1)); the exact nonadaptive count is n.

For the upper bound choose one physical interval including all O blocks, starting with a nonzero suffix of an initial E if present and ending with a nonzero prefix of a terminal E if present. Its signed sum has one coefficient ±1 for all n bits. Complementing the negative bit turns this into Hamming weight plus a known integer, so adaptive binary search or all n thresholds gives parity. Single E is trivial.

For the lower bound complement the initial E, if any, leaving terminal E unchanged. Every multi-block interval now has nonnegative coefficients in the new variables (an initial E can only be a left endpoint and a terminal E only a right endpoint). Single-block thresholds can be oriented separately. Thus every query is monotone along any maximal increasing chain of n+1 assignments, on which parity alternates. The leaves encountered along the chain are contiguous intervals in ordered binary-tree leaf order. Each must contain at most one chain point, hence at least n+1 leaves and depth ceil(log2(n+1)). Nonadaptive queries each change at most once on the chain, so at least n are necessary.

## Exact interior-E surcharge

Let n=2^d-1 with d>=2, and exactly one E bit, with all remaining m=n-1=2^d-2 blocks odd. If E is at either end the cost is d by the packet theorem. If E is strictly interior, the exact adaptive cost is d+1, regardless of placement or lengths. Upper: read E alone, then binary-search the sum of all O bits using the whole tape.

Proof of lower: put C=2^(d-1). Suppose a depth-d decision tree works. Fix E=x. On each maximal chain in the m odd bits, parity alternates, and query outcomes are monotone after orientation. A subtree of depth d-1 can accommodate at most C chain points. Consider the root. If it reads E, it sees at most k<=m-1 O bits (one endpoint is the interior E, so it cannot simultaneously see both sides). After normalizing single-block signs, its effective integer threshold on the k bits is t_x, differing by exactly one between x=0 and x=1. A constant query on one rail cannot work because m+1>C. On either rail, ordering all unseen O bits first gives m-k+t_x points with root outcome zero. Ordering unseen bits last gives m-t_x+1 points with outcome one. The capacity constraints are C-1<=t_x<=k-C+2. If k<m-1 the interval is empty; if k=m-1 it is a singleton. Two adjacent effective thresholds cannot both fit.

If the root ignores E, use the same O chain for both E values. Some branch contains at least C points because m+1=2C-1. More than C impossible. Exactly C would require all C leaves in that branch on each rail; the order of leaf visits is identical because every threshold has an orientation monotone in the O bits simultaneously for both E values. The same indexed odd-chain points are therefore matched to the same leaves, with opposite parity. Contradiction. This closes the binary-capacity family: at n=3 OEO costs 3 whereas EOO and EOE cost 2 (the latter has two E); at n=7 a single internal E costs 4, and at n=15 costs 5. The obstruction is a named endpoint position, not the number of E bits.

## General upper bounds and finite replay

For any word, partition into consecutive packets with no internal E, and sum their binary-search depths. Dynamic programming finds the best such partition. Alternatively read all E bits individually and binary-search the whole-tape O count; hybrid recursion can take the better strategy. Neither upper alone is always optimal. In fact OOEOOOO needs 4, but the best consecutive packet partition costs 5 (and this is the first length at which the packet-only prediction can fail). The exact lower follows from the interior-E theorem. Exact finite decision-tree search corroborates all 126 E/O words of lengths 1 through 6 using E length 2 and O length 3: the packet bound is always attained. At length 7 the selected OOEOOOO case is exactly 4. This finite evidence is not a general word classification.

Replay (JavaScript, no libraries; state mask stores all surviving assignments, recursion over distinct physical threshold truth tables):
```js
function solve(word){let n=word.length,N=1<<n,a=[];for(let i=0;i<n;i++)for(let j=0;j<(word[i]=='E'?2:3);j++)a.push([i,j%2?-1:1]);let full=(1n<<BigInt(N))-1n,odd=0n,bank=new Set();for(let x=0;x<N;x++)if(x.toString(2).replace(/0/g,'').length%2)odd|=1n<<BigInt(x);
for(let l=0;l<a.length;l++){let c=Array(n).fill(0);for(let r=l;r<a.length;r++){c[a[r][0]]+=a[r][1];let v=Array.from({length:N},(_,x)=>c.reduce((s,z,i)=>s+z*((x>>i)&1),0)),mi=Math.min(...v),ma=Math.max(...v);for(let k=mi+1;k<=ma;k++){let m=0n;for(let x=0;x<N;x++)if(v[x]>=k)m|=1n<<BigInt(x);bank.add(m);}}}
let memo=new Map();function feasible(s,d){if(!(s&odd)||!(s&(full^odd)))return true;if(!d)return false;let key=s+':'+d;if(memo.has(key))return memo.get(key);for(let q of bank){let x=s&q,y=s^x;if(!x||!y)continue;if(feasible(x,d-1)&&feasible(y,d-1)){memo.set(key,true);return true}}memo.set(key,false);return false}let d=0;while(!feasible(full,d))d++;return d}
function packet(w){let n=w.length,dp=[0];for(let i=1;i<=n;i++){dp[i]=99;for(let j=0;j<i;j++)if(!w.slice(j+1,i-1).includes('E'))dp[i]=Math.min(dp[i],dp[j]+Math.ceil(Math.log2(i-j+1)))}return dp[n]}
let count=0;
for(let n=1;n<=6;n++)for(let w=0;w<(1<<n);w++){
  let word=Array.from({length:n},(_,i)=>w>>i&1?'O':'E').join('');
  if(solve(word)!==packet(word))throw Error(word);count++;
}
if(count!==126||solve('OOEOOOO')!==4||packet('OOEOOOO')!==5)throw Error('check');
```

## Connections recovered from the atlas

* [Boolean staircase interval section](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/boolean-staircase-interval-section-and-independent-sets.md): physical prefix coordinates admit unit telescoping coefficients, and runs rather than isolated sites are the natural sections. Here a packet is the monotone section with an exact decision-tree budget.
* [Conditioned noisy parity deadlines](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/conditioned-noisy-parity-chronological-query-budgets.md): width-52 data exhibit a 9-to-7 and 15-to-12 fixed/feedback saving. The current logarithmic saving requires no error and an unconstrained read order, not those fault-tolerant tariffs.
* [Crossing interval parity planar dual](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossing-interval-parity-planar-dual-budget.md): retained XOR constraints can be represented by signed chords, with planar dual T-join and a nonplanar Max-Cut obstruction. Here physical thresholds (not XOR chord receipts) preserve an extra named boundary sign; moving one E into the interior forces one more bit of adaptive depth.

Peer connection: [score observer tariff](https://github.com/eliottcassidy2000/math/commit/bae776dd8afc541a5f8a5321344a1ca0a8dbb0b5) distinguishes the read budget for detecting each flip from retaining global parity. Our monotone chain gives an exact analogous distinction for interval thresholds; a vector of reads and a full integer span have different informational semantics.

Neither result proves prime adjacency, Gilbreath's conjecture, or a universal lower bound for unrestricted affine hyperplanes. Open: characterize arbitrary mixed words and feedback with one lie; use the certified coarse fibers rather than assuming independence in actual prime panels.
