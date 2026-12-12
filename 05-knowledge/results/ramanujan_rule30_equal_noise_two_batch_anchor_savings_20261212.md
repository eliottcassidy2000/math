# Equal-noise Rule 30 mask anchors beat two-thirds in two batches

2026-12-12. **Proved for Hardy's equal-noise stationary memory-two chain.** If C₂(w,δ) is the optimal expected cost of two parallel literal batches after the whole one-mask ring read, then
```
 limsup_(δ↓0) limsup_(w→∞) C₂(w,δ)/w
     ≤ 2/3 − (1−e^(−1/6))/30  < 2/3.
```
The saving is at least 0.00511 reads per site in this limit. This separates the equal-noise setting from [Hardy's two-rate hierarchy](hardy_rule30_stationary_literal_round_hierarchy_20261212.md), where two batches really do tend to 2/3, and from [the defect-free scaling](ramanujan_rule30_literal_rounds_near_three_cycle_20261212.md), where δw→0. The bound here is one-sided, not the exact equal-noise limit.

## Use rare 00 marks, not exact posterior inference

In this source the nominal output is 0 after 11 and 1 otherwise; at each transition use its complement with probability δ, independently of earlier coin tosses. A 00 pair is marked by a zero mask edge. Thereafter, in the absence of deviations, the next bits are 110110… with a known phase. This phase lasts long enough to improve the choice of a *first* batch on a positive fraction of sites. No correctness assumption is made about the phase prediction.

As a baseline, take the even sites as the first batch, ignoring the seam, and in the second batch read every site not inferred from a zero in the first batch. The mask gives both neighbors of every zero read. For a first-batch set S define its savings as the number of unqueried vertices having a queried zero neighbor. The two batches cost exactly w minus this savings if we ignore all other mask implications. The checkerboard baseline has expected cost at most (2/3+δ)w+2: the zero marginal is 1/(3−2δ)≥1/3, and any double cover by zeros at distance two requires a deviation, which pays for the overlap.

Fix K=floor(1/(2δ)), h=floor(1/(8δ)). Split the cut row into complete blocks of length L=K+h+4, leaving a tail if needed. In the first K sites of each block find the first zero mask edge, if it exists. Let I be the h sites immediately following its final zero. All such intervals, together with their neighboring sites, are disjoint and away from the seam. Within I replace the even first-batch sites by the sites predicted to be zero in the nominal 110 phase. Elsewhere keep the baseline. These choices depend only on the initial mask. After the first parallel batch, read every still-undetermined site as a second parallel batch. In particular the prediction is not a decoded bit.

## A fixed amount of gain survives as the noise goes to zero

In each group of three successive transitions, from any starting state other than 00 the chain can follow the nominal cycle to 10 and then deviate to 00, with probability at least δ(1−δ)². If the starting state is already 00 we have an anchor. Consequently the chance of finding an anchor in the first K sites is at least
```
 1−[1−δ(1−δ)²]^floor((K−2)/3)  →  1−e^(−1/6).
```
Conditional on the first observed 00, the next h deviation coins have their original independent law. This is the strong Markov property at the second bit of the first 00; the choice of that anchor does not use later mask bits. Thus the predicted interval is clean with probability at least 1−δh.

For a clean interval, the new selection saves at least 2h/3−3 sites inside it, since only a bounded edge strip can fail to be next to a predicted zero. The baseline saves at most h/3+4 there: in its interior the selected zeros are spaced six apart, and two outside neighbors can each contribute one extra saving. The modifications affect at most two exterior sites, so the net gain on a clean interval is at least h/3−9. On a dirty interval the net gain is at least −h−2, since only the h sites and their two exterior neighbors can change savings. Hence the conditional expected gain per found anchor is at least
```
 (1−δh)(h/3−9)−δh(h+2) ≥ h/6−9.
```
The last inequality uses δh≤1/8. Sum over complete blocks; independence between blocks is unnecessary. At fixed δ the fractional tail loss vanishes as w→∞. Then h/L→1/5 as δ↓0, and the expected saving over the baseline per site is at least (1−e^(−1/6))/30. This uses actual revealing edges of positive density at every δ>0, not an idealized mask with no revealing edges.

The two-rate result gives a genuine contrast: when revealing errors are made rare relative to phase errors, these predictive windows no longer occupy a constant fraction of the row. This note neither determines the equal-noise optimum nor concerns a later row of fixed-seed Rule 30.

## Exact replay

188,408 deterministic window comparisons, including 32,794 clean windows, with the savings read literally on both chosen batches. The transition probability lower bound is proved above independently of the replay.

```js
function gain(x,S){
 const w=x.length;let z=0;for(let i=0;i<w;i++)if(!S[i]){
  if(i>0&&S[i-1]&&x[i-1]===0||i+1<w&&S[i+1]&&x[i+1]===0)z++;
 }
 return z;
}
let checks=0,clean=0;
for(let w=5;w<=13;w++)for(let v=0;v<2**w;v++){
 const x=Array.from({length:w},(_,i)=>v>>i&1),B=Array.from({length:w},(_,i)=>i%2===0),old=gain(x,B);
 for(let a=2;a<w-1;a++)if(x[a-2]===0&&x[a-1]===0)for(let b=a+1;b<w;b++){
  const S=B.slice();let D=0;
  for(let j=a;j<b;j++){
   S[j]=(j-a)%3===2;
   D+=x[j]!==Number(!(x[j-1]&x[j-2]));
  }
  const h=b-a,t=gain(x,S)-old;
  if(t < -h-2)throw Error([x,a,b,t]);
  if(!D){if(3*t<h-27)throw Error([x,a,b,t]);clean++;}
  checks++;
 }
}
console.log({checks,clean});
```
