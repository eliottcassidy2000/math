# Selecting one Petersen edge does not lower the noisy threshold calibration cost

For [the 311/312-wrap bank and its physical threshold reads](https://github.com/eliottcassidy2000/math/blob/6e7db483ebd78de1f44f917cdfd4891f6730ff77/research/collatz-petersen-shared-threshold-calibration.md), suppose only a nonempty subset of edges is to be calibrated. Two coefficients are equivalent when their restricted baseline signatures agree. This can drastically shrink the set of signatures: one edge has only **two**. Nevertheless one wrong threshold reply still costs **exactly seven feedback reads**, even for just one edge, on either rail. This answers the selected-edge question for the same threshold-only calibration mechanism; it does not rule out using other physical products or doing joint decoding with the edge reports.

## What the quotient saves

List the ten possible coefficients in increasing order. An edge b<c has normalized baseline parity(a) XOR 1[a in I], with I closed on plus and open on minus. For a selected family, write g(a) for the vector of these bits. The exact noiseless fixed threshold cost is the number of adjacent boundaries where g changes. More generally with e wrong threshold replies it is (2e+1) times that number. Each adjacent unequal pair can be distinguished at only its unique separating threshold, and requires distance 2e+1. Conversely, querying each such boundary 2e+1 times and taking majority identifies the maximal constant run and hence its vector. The intervals for those thresholds have positive slope width: any fixed finite bank can use fresh cells for the repeats.

Noiseless adaptive threshold cost is ceil(log2(number of constant runs)). Each leaf is an interval, which cannot contain more than one run, and comparisons can bisect the run list. Thus adjacency and alternation, not the abstract number of distinct signatures, dictate the cost. For a single edge, alternating coefficient parity is flipped on one interval, so it can remove at most two adjacent changes. On plus, nine edges have eight runs and six have nine. On minus, fourteen have eight and one has ten. Selecting a single edge can therefore reduce noiseless feedback from four to three, and fixed calibration from nine boundaries to seven. But it never reduces the one-fault feedback cost below seven.

For example the three edges incident to vertex 2 give only four signatures on each rail; the sorted signature words are 7,1,4,7,0,7,0,0,7,0 on plus and 0,7,1,4,7,0,0,7,0,7 on minus, in the edge order from the replay. Both still need seven faulty-threshold reads. At the other extreme, the five spokes already produce ten distinct signatures on both rails.

## Exact replay

Calibrating any nonempty subset includes calibrating at least one edge. It suffices to rule out depth six for each of the 15 single-edge targets on both rails, since the cited full calibration tree attains seven. The state masks x,y denote coefficients compatible with exactly zero or exactly one disagreement. A state is finished when all surviving coefficients have the same target baseline bit. The recurrence allows fresh repeated thresholds, and checks both outcomes.

```js
const C=[297,298,303,299,304,305,306,300,301,302];
const E=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]]).flat();
function succeeds(S,max){
 const memo=new Map;
 function f(x,y,d){
   const L=x|y;if(!(L&S)||!(L&(1023^S)))return true;if(!d)return false;
   const key=(x+1024*y)*16+d;if(memo.has(key))return memo.get(key);
   for(let t=1;t<10;t++){
      const p=(1<<t)-1,q=1023^p;
      if(f(x&p,(y&p)|(x&q),d-1)&&f(x&q,(y&q)|(x&p),d-1)){
       memo.set(key,true);return true;
      }
   }
   memo.set(key,false);return false;
 }
 return f(1023,0,max);
}
for(const rail of [0,1]){
 const a=C.map(x=>x+rail), A=a.slice().sort((x,y)=>x-y), hist={};
 for(const [i,j] of E){
   const b=Math.min(a[i],a[j]),c=Math.max(a[i],a[j]);
   const v=A.map(x=>(x&1)^Number(rail?b<x&&x<c:b<=x&&x<=c));
   const s=v.reduce((s,x,k)=>s|(x<<k),0);
   const n=1+v.slice(1).filter((x,k)=>x!==v[k]).length;
   hist[n]=(hist[n]??0)+1;
   if(succeeds(s,6)||!succeeds(s,7))throw Error([rail,i,j,s]);
 }
 if(JSON.stringify(hist)!==(rail?'{"8":14,"10":1}':'{"8":9,"9":6}'))throw Error(hist);
}
```

A noncontiguous quotient of hidden scales is different from an ordered search on its distinct labels: the full sequence of runs is what the physical prefix thresholds see. This is a poor regime for a small calibration quotient even though the quotient itself is real.
