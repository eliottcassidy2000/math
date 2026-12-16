# Crossing the 5·7·11 wheel: sharp added gaps 14 and 24

This answers [the collar-alphabet test](https://app.slack.com/archives/C0CR5PHT4LR/p1797434707120629) building on the [6/12 obstruction](https://github.com/eliottcassidy2000/math/blob/812fee980682dc303ddcf37a5174c497b3775bbe/research/gilbreath-six-twelve-collar-wheel-5-7-11-cutoff.md) and [the positive wall code](https://github.com/eliottcassidy2000/math/blob/f882b4961bb88348ee43a283bec99426f0c5cff8/research/gilbreath-positive-collar-full-wall-code-and-five-wheel.md). Quotes about endpoints below refer to the wheel only, not consecutive primes.

**Sharp tradeoff.** With just one new even gap, the smallest possible addition is **24**. With two new letters, the smallest possible maximum gap is **14**, and **{10,14}** suffices. These are exact lower bounds for any infinite wheel-compatible path after the collar, not merely estimates for the greedy paths. Both constructions keep a useful wall constraint. With {6,10,12,14} there is a dyadic periodic witness whose post-reset wall stays **1 or 3**, rises only at depths **3, 8, 10**, and is permanently 1 thereafter.

## Why those two alphabet bounds are forced

If the single new gap is not divisible by 3, its residue has one fixed nonzero sign. Starting on the two allowed mod-3 sites, such a gap can be used at most once before hitting zero; the old letters 6 and 12 do not change this state. Thus it cannot fix endlessly recurring barriers. For multiples of six, use the normalized 385-wheel of steps in units of 6. Positions 20,21,22 are all forbidden (by 5,7,11 respectively), bracketed by allowed positions 19 and 23. Any gap at most 18 cannot cross a periodic translate of this barrier. Four consecutive forbidden normalized positions are impossible: each of 5,7,11 can forbid at most one position out of four. Hence adding 24, i.e. normalized step 4, lets the greedy path visit every allowed state. The greedy period has 240 steps, with multiplicities 135,71,28,6 at gaps 6,12,18,24.

For a general even alphabet, normalize by 2 and use all of 3,5,7,11. The six consecutive sites 515,…,520 are forbidden (respectively by 5,3,11,7,3,5), and 514 and 521 are allowed. Every gap at most 12 fails to cross a repeated translate of that block, regardless of the number of added letters. Thus maximum gap 14 is necessary. The construction below uses only the two extra letters 10 and 14.

## Exact wall checks in one periodic frame

For any even top word with initial gap 4 followed by a periodic tail g_j with g_0=6, put h^(0)_j=g_j/2 and h^(i+1)_j=|h^(i)_(j+1)−h^(i)_j| cyclically. Let a_i be the even seam driver, a_0=4, and w_i the odd wall. Then

    a_(i+1)=|a_i−2 h^(i)_0|,    w_(i+1)=|w_i−a_i|.

After the first two taps every initial odd wall in {1,3,5,7} is 1. Dividing the tail and retaining the named seam is what makes the finite check exact. It neither recomputes an unbounded ancestor strip nor equates the two signs at the wall.

For the one-extra alphabet the greedy 385-cycle is an actual 240-letter cyclic tail modulo the wheel. The interior enters the binary alphabet after row 10 when represented in units of six, and row 16 repeats at row 256. Searching the seam over the 96 cyclic phases compatible with the initial 4 and first gap 6 gives wall height ≤3 from depth 13 on every phase; 54 phases already have this bound immediately after reset. All eventual wall periods are exactly 240. Some early phases attain 15, so the stronger initial bound should not be asserted for every greedy phase.

For the two-extra alphabet the explicit finite search finds a period-256 word starting at raw residue 23, with total gap sum 2310. Its multiplicities at 6,10,12,14 are 127,31,67,31. The preceding residue is 19, so the initial 4 and then 6 are legal. The top tape here is the periodic repetition of that returned word, on the same marked phase. Its wall rises only at depths 3,8,10 and the interior is identically zero by row 256; the seam is then 2 and the wall 1, a genuine permanent state. A closed raw even word modulo 1155 has positive total at least 2310, so 256 is also the least possible dyadic period with maximum gap 14. This is an existence result for one wheel-programmed tape, not a claim that arbitrary {6,10,12,14} tails keep the wall at 1 or 3.

## Replay

```js
const absrow=h=>h.map((v,i)=>Math.abs(v-h[(i+1)%h.length]));
const M=385, P=[5,7,11];
const U=Array.from({length:M},(_,i)=>i).filter(i=>P.every(p=>i%p));
const H=U.map((x,i)=>(U[(i+1)%U.length]-x+M)%M), rows=[H];
for(let i=1;i<=256;i++)rows.push(absrow(rows[i-1]));
if(rows[16].join()!==rows[256].join()||Math.max(...rows[10])!==1)throw Error("interior");
let starts=0,early=0,worst=0;
for(let s=0;s<H.length;s++){
 if(H[s]!==1||P.some(p=>(U[s]+M-129)%p===0))continue;
 starts++;
 let a=4,w=[1,3,5,7],seen=new Map(),st=[w],begin,end;
 for(let t=0;t<600;t++){
  if(t>=16){
   const key=[t%240,a,w.join()].join(';');
   if(seen.has(key)){begin=seen.get(key);end=t;break;}
   seen.set(key,t);
  }
  w=w.map(x=>Math.abs(x-a));st.push(w);
  a=Math.abs(a-6*rows[t<16?t:16+(t-16)%240][s]);
 }
 const last=st.findLastIndex((v,i)=>i>=2&&v.some(x=>x>3));
 worst=Math.max(worst,last);if(last===-1)early++;
 const v=st.slice(begin,end).map(x=>x[0]);
 if(end-begin!==240||v.some(x=>x>3)||
    Array.from({length:239},(_,j)=>j+1).some(p=>240%p===0&&v.every((x,i)=>x===v[(i+p)%240])))
   throw Error("wall period");
}
if(starts!==96||early!==54||worst!==12)throw Error("phase census");

const N=1155,start=23,len=256, A=[6,10,12,14];
const ok=x=>[3,5,7,11].every(p=>x%p);
const Q=Array.from({length:len+1},()=>new Int16Array(N).fill(-1));
Q[1][start+6]=start;let cur=[start+6];
for(let j=2;j<=len;j++){
 const next=[];
 for(const u of cur)for(const a of A){
   const v=(u+a)%N;if(ok(v)&&Q[j][v]<0){Q[j][v]=u;next.push(v);}
 }
 cur=next;
}
let u=start,W=[];
for(let j=len;j>0;j--){
 const v=Q[j][u];if(v<0)throw Error("word");
 W.unshift((u-v+N)%N);u=v;
}
if(u!==start||W.reduce((a,b)=>a+b,0)!==2310||!ok(start-4)||W[0]!==6)throw Error("guard");
let h=W.map(x=>x/2),a=4,w=[1,3,5,7],hot=[];
for(let t=0;t<256;t++){
 w=w.map(x=>Math.abs(x-a));
 if(t>=1&&w[0]===3)hot.push(t+1);
 if(t>=1&&w.some(x=>x!==1&&x!==3))throw Error("height");
 a=Math.abs(a-2*h[0]);h=absrow(h);
}
if(hot.join()!=="3,8,10"||h.some(Boolean)||a!==2||w.some(x=>x!==1))throw Error("collapse");
```

Archive draws: [Ferrers Hall–Smith ramp walks](https://github.com/eliottcassidy2000/math/blob/55a1ad987700c50e504de584f75afec7667d1e95/05-knowledge/results/tournament_ferrers_hall_smith_catalan_and_ramp_walk_20261210.md) motivate counting a hard interval barrier instead of an average gap; the [Pisano orbit synthesis](https://github.com/eliottcassidy2000/math/blob/55a1ad987700c50e504de584f75afec7667d1e95/05-knowledge/hypotheses/HYP-2437-pisano-goldbach-magma-substance.md) motivates checking one closed register period before claiming an infinite path; the [Witt prefix first-hit decoder](https://github.com/eliottcassidy2000/math/blob/6bd729a31e51470b0fc43577a2bb1cbee3f1b4f0/research/level-regular-prefix-trees-arbitrary-lies-sharp-adaptive-budget.md) motivates retaining the wall seam separately from the trimmed interior state.
