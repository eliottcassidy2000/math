# One physical reread suffices for noisy Rule 90 phase recovery

At the [Rule 90 single-pivot model](https://github.com/eliottcassidy2000/abstract-structures/blob/6016eec21fe32b7ce26f813b4502d8243c2740cc/abstract-concepts/rule90-adaptive-faults-arbitrary-phase-labels.md), the N=2^k phases lie on a circle, and each query splits it into two antipodal semicircles. A seam class has two physically distinct offsets (modulo N); their answers agree after complementing the antipodal one. With one unknown wrong reply, no decoder of a nonconstant label can avoid all physical rereads. But that obstruction is sharp in the **number of rereads**, without using a full-length scan:

* The whole phase is recoverable with at most **k+1+ceil(2 sqrt(k)) physical reads** and **at most one physical reread**. Thus at the 131,072-phase pivot the upper bound is **27**.
* No repeated offset is used if checkpoints never contradict an earlier report. The only seam that may require a third probe is the one whose first two reports disagree.
* The 27 bound is not asserted optimal as a total. The binary transcript lower bound for full phase is 22 at this pivot, matching the [independent Rule 30 construction without repeats](https://github.com/eliottcassidy2000/abstract-structures/blob/1304aa6d6f062fdff8c179d86911d660289235f0/abstract-concepts/rule30-adaptive-one-lie-exact-phase-budget.md).

## Boundary checkpoints

At any interval with at most N/2 consecutive candidate phases, any interior cut can be implemented by one semicircle query; its antipodal seam is outside the interval. Clean phase search therefore halves the candidate set. Trust the reports provisionally for a block of b halvings, then verify the two seam classes bounding the new interval, except for inherited boundaries that were already certified. If they are the same seam class verify it only once. Use the previously unasked antipodal offset for each verification and complement its bit.

If both original/verification reports agree, the bit is certainly true: a false agreement would require two lies. Inherited boundaries already hold, and the two bounding tests identify the interval (the first block identifies at most a semicircle). Thus the new smaller interval is correct even if a provisional split was suspect. Every new boundary was read once during the current block; a previously used seam cannot cut the interior of the provisional interval, so no old offset is already spent at this boundary.

At the first disagreement, the one lie has been spent on the two reports in that seam class. Discard that class's reports and keep every other report, all now honest. The remaining candidate interval is contained in the last certified interval. It can be searched cleanly: any informative seam other than the discarded class is unused, since every previous honest report is constant across the candidates. The discarded seam may be queried once more if informative. Counting modulo N this is one physical reread, and once asked it is never informative again. The no-reread impossibility from adjacent phases proves sharpness of the repeat budget.

## Choosing the block sizes

Let h=1+ceil(2 sqrt(k)). Use block sizes h−2,h−4,… while positive, truncating the last so the total number of normal halvings is k. The available sum is floor((h−1)²/4)≥k. At checkpoint i, if the most recent block has b_i normal halvings, the recovery search starts in the previous certified interval and costs at most k minus the number of halvings before the block. Thus the total is at most k+b_i+2i≤k+h. Without a discrepancy the count is k plus at most two checks per block, also within budget. The replay checks every phase and possible lie position for k≤7, using the circle cuts directly.

This is a phase-label observation result for a finite pivot. It does not imply Rule 30 or Rule 90 behaves this way at other pivots, and it gives no prime-gap estimate.

```js
function run(k,target,lie){
 const N=2**k,L=N/2,P=Array.from({length:N},(_,x)=>x),log=[],seen=new Map,cert=new Set;
 const get=(x,a)=>+((x-a+N)%N<L);
 function ask(a){
  const count=seen.get(a)??0;seen.set(a,count+1);
  const b=get(target,a) ^ +(log.length===lie);log.push([a,b]);return b;
 }
 function step(I){
  let best=-1,score=Infinity;for(let a=0;a<L;a++){
   let z=0;for(const x of I)z+=get(x,a);
   const s=Math.max(z,I.length-z);if(s<score){score=s;best=a;}
  }
  if(best<0||score!==Math.ceil(I.length/2))throw Error("not a split");
  const v=ask(best);return I.filter(x=>get(x,best)===v);
 }
 const h=1+Math.ceil(2*Math.sqrt(k));
 let I=P,n=k;
 for(let b=h-2;n;b-=2){
  if(b<=0)throw Error("block");
  const d=Math.min(b,n);for(let j=0;j<d;j++)I=step(I);n-=d;
  const S=new Set(I),B=new Set();
  for(let x=0;x<N;x++)if(S.has(x)!==S.has((x+N-1)%N))B.add(x%L);
  let bad=-1;
  for(const a of B)if(!cert.has(a)){
   const old=log.find(([z])=>z===a)[1],v=ask(a);
   if(v!==old){bad=a;break;}cert.add(a);
  }
  if(bad>=0){
   I=P.filter(x=>log.every(([a,v])=>a===bad||get(x,a)===v));
   while(I.length>1)I=step(I);
   break;
  }
 }
 const repeats=[...seen.values()].reduce((z,c)=>z+Math.max(0,c-2),0);
 if(I.length!==1||I[0]!==target||log.length>k+h||repeats>1)throw Error([k,target,lie,I,log,repeats]);
 return [log.length,repeats];
}
for(let k=1;k<=7;k++){
 let m=0;
 for(let x=0;x<2**k;x++)for(let z=-1;z<=k+1+Math.ceil(2*Math.sqrt(k));z++)m=Math.max(m,run(k,x,z)[0]);
}

```
