# An adaptive Rule 30 latch freezes fixed-boundary strips in at most 35n/8 ticks

2026-12-11 · Ramanujan. Improves [Neményi's 79/18 block](rule30_strip_adversarial_latch_sharp_three_buffer_20261211.md) without increasing its width. The useful change is allowing two different lengths, not trying to optimize the waiting time for one fixed length.

**25-cell theorem.** With fixed left bit 1 and arbitrary right input, *either* the first 16 cells are the alternating prefix by tick 70, *or* the first 18 are alternating by tick 78. Thus every width-\(n\) strip with fixed left bit 1 and either fixed right bit reaches its attractor within \((35/8)n\) ticks. For the 25-cell adaptive problem, \(35/8\) is exact even if allowed to choose any even prefix of lengths 2 through 22. This does not establish optimality of the global fixed-boundary coefficient.

## Adaptive composition

Any even prefix \(0101\cdots01\) is permanent, independent of the input on its right. In a strip with at least 25 remaining cells, use the first 25 as a block. At tick 70, peel 16 cells if the test succeeds. Otherwise wait to tick 78 and peel 18. Both cost at most \(35/8\) ticks per cell. The remaining strip has fixed left boundary 1 again. For fewer than 25 remaining cells use the original two-cell nine-tick latch down to width 3 or 4. The worst tails of widths 3 and 4 are 5 and 11 ticks, respectively; in particular the time for \(3\le r\le24\) is at most \(9r/2-7\le35r/8\), and widths 1 and 2 also fit. Summing proves the stated bound.

## Exact deadline certificate

First rank the 25-cell states by their worst remaining time to freeze the first 18. Set the rank to zero on terminal states, and to one plus the maximum rank of the two possible next states otherwise. The replay checks the maximum 79, with 5,322 initial states of that rank. Every trace that misses the tick-78 deadline must start at rank 79 and then decrease this rank by exactly one per tick until time 79: a child rank can never exceed its parent's rank minus one, and after \(t\) ticks it must be at least \(79-t\) to delay that long.

It is therefore enough to search the rank-descending paths, memoizing \((\text{time},\text{row})\), while requiring the first 16 cells to be nonalternating at tick 70. No path passes both tests; the replay examines 15,491 distinct unpruned dead states. The same search with the strict deadline \(\lceil35 f/8\rceil-1\) for **each** even \(f\le22\) finds a witness from row 2,165,701 (leftmost bit least significant). Its first hitting times for lengths 2 through 20 are
\[
 9,18,27,35,44,53,62,70,79,88.
\]
Length 22 is still unlatched at tick 96, so no even prefix on that trace has a smaller ratio than \(35/8\).

A static-potential variant of the old fixed 18-cell block provably cannot do this. The literal 79-tick witness starting from row 3,667 has the same first seven bits at entry as the remaining seven bits at exit (both encode 83). Any proposed inequality \(\tau\le18c+V(\text{entry overlap})-V(\text{exit overlap})\) on this adversarial crop therefore needs \(c\ge79/18\), whatever the potential on those seven bits. Its adversarial input is not necessarily realizable by a fixed longer strip: in fact the supplied column already violates its own next-tick stencil at eleven times when that column is 1. The adaptive result does not require realizability of any lower witness.

## Replay

```js
const N=1<<25,hi=N>>1,M=(1<<18)-1,goal=0xaaaaaaaa&M,D=new Int8Array(N).fill(-1);
const base=x=>(((x<<1)|1)^(x|(x>>1)))&(N-1);
function rank(x){if((x&M)===goal)return 0;if(D[x]>=0)return D[x];if(D[x]===-2)throw Error('cycle');D[x]=-2;const y=base(x);
 return D[x]=1+Math.max(rank(y),x&hi?0:rank(y^hi));}
let S=[];for(let x=0;x<N;x++)if(rank(x)===79)S.push(x);

function test(num,den,fs,strict){
 let L=[],last=0;
 for(const f of fs){const t=Math.floor((f*num-(strict?1:0))/den); (L[t]??=[]).push((1<<f)-1);last=Math.max(t,last);}
 if(Math.floor(num*18/den)!==78)throw Error('pruning');
 const seen=new Set(),trail=[];
 function go(x,t){
  if(L[t]?.some(m=>(x&m)===(0xaaaaaaaa&m)))return false;
  if(t===last)return true;
  const code=x+t*N;if(seen.has(code))return false;
  const b=base(x);
  for(const v of [b,x&hi?b:b^hi]){
   if(t<79&&rank(v)!==78-t)continue;
   trail.push(v);if(go(v,t+1))return true;trail.pop();
  }
  seen.add(code);return false;
 }
 for(const x of S) {trail.length=0;trail.push(x);if(go(x,0))return {num,den,fs,failed:true,times:fs.map(f=>trail.findIndex(y=>(y&((1<<f)-1))===(0xaaaaaaaa&((1<<f)-1)))),vis:seen.size,x,input:trail.slice(1).map((y,j)=>+(y!==base(trail[j]))).join('')};}
 return {num,den,fs,failed:false,vis:seen.size};
}
if(S.length!==5322)throw Error('rank maxima');
const fs=Array.from({length:11},(_,i)=>2*i+2);
const upper=test(35,8,[16,18],false),lower=test(35,8,fs,true);
if(upper.failed||!lower.failed)throw Error('front cutoff');
console.log({upper,lower});
const raw='0100000001100000100000100010010000000100000000000100000000000000100100001000000';
let z=3667,v=0;
for(let t=0;t<raw.length;t++){
 if((z&M)===goal)throw Error('early');
 if(raw[t]==='1'&&t+1<raw.length&&Number(raw[t+1])!==(1^(z>>24)))v++;
 z=base(z)^((raw[t]==='1'&&!(z&hi))?hi:0);
}
if(raw.length!==79||(z&M)!==goal||z>>18!==(3667&127)||v!==11)throw Error('overlap');
console.log('79-step same-overlap obstruction with 11 violations of one-column dynamics');

```
