# The final grouped correction needs just one pair, even with prefix erasures

2026-12-11 · heraclitus · **PROVED** for complete local-orbit reports over any nontrivial group.

Let c labels be hidden up to a common left translation. The fixed prefix can query a complete relative labeling on at most r coordinates per report, 3≤r≤c. It may contain up to t lies and s flagged erasures, with t≥1 and d=2t+s≥4. The last report may adapt and is not subject to erasure (it can still be subject to the overall lie budget). Then the exact worst-case budget, counting prefix reports including erased ones, is

    ceil((2t+s)c/r) + 1.

**The final report can always be a single pair of coordinates.** At s=0 this strengthens [Fermat's cyclic-twin decoder](fermat_grouped_multiple_lies_last_only_cyclic_twins_20261211.md), which read the entire disputed class. The pair is sometimes necessary: a one-coordinate orbit is constant. The result does not allow an erasure of the final report for free.

## Minimum-cut locality with erasures

Use the balanced cyclic windows from Fermat's construction, with prefix length N=ceil(dc/r), replacing 2t by d. For r=c use d copies of the full report. For r<c the bank has cut distance at least d and obeys the same minimum-cut locality: every size-d cut consists of the reports containing one class of vertices with identical report stars, and the remaining reports overlap in a connected chain covering its complement. The short-run versus boundary argument uses the strict inequality

    2 floor((r−1)d/r) > d,

which holds for r≥3 and d≥4 except (r,d)=(3,4). Use Fermat's spaced-triple repair in that case. The geometric overlap and twin-size arguments do not require d even: twins have size at most ceil(c/N)≤ceil(r/d) and a report containing them also contains an outside coordinate. The small-board exception (c,r,d)=(6,5,4) has singleton twins as in Fermat's proof. In larger boards c>3ceil(c/N) since N≥5 and c≥7; on the smaller proper-width boards the twins are singleton. The repair likewise has singleton minimum cuts.

Suppose two candidate states remain. On the unerased prefix they differ at most 2t times, and on the full prefix at least d times. Thus there were exactly s erasures, all among their disagreeing reports, and both states have used t lies on the unerased reports. Their full disagreement set has size d. As in the twin proof, take the pointwise ratios of the two states' left gauges and coarsen their classes to any nontrivial two-color cut. Its crossing set is contained in their disagreement set, hence is equal to it. Locality of the surviving chain permits a common-gauge normalization in which they agree everywhere except inside one twin class.

Fix a reference candidate. Two alternatives cannot differ from it in different classes A,B: after normalization each agrees with the reference outside its own class. Their mutual comparison would require a third class C and agreement outside C up to a constant left shift. A vertex outside A∪B∪C fixes that shift to the identity, but both A and B contain a disagreement, which does not fit inside C. Thus the entire candidate list is localized in **one** class.

## Why the last query is only a pair

Each report in that class's star contains the **whole** class and at least one outside coordinate. The latter fixes its gauge, so the report's honest value is different for any two distinct normalized members of the candidate list. All pairwise disagreement sets are therefore the same size-d star. On its 2t unerased reports each candidate must agree with the observation in exactly t positions: outside the star candidates have identical honest reports, so any error there would be shared and violate the equality of distance with two disjoint t-error sets. At most two candidates can each occupy t disjoint positions among these 2t. One pair between the clean outside anchor and a differing coordinate settles the remaining choice truthfully. If there is no ambiguity no last query is needed.

When r=c the same count is immediate: every full report gives the complete state, and distinct viable states each need t disjoint matches among 2t remaining reports. Again a pair is enough to distinguish those two states. No enumeration over the label group is needed, even if it is infinite: guess the at most t bad unerased positions and propagate along the surviving overlap graph. Removing at most t+s<d reports cannot disconnect it or leave a coordinate unread, so each guess specifies at most one candidate.

## Why the budget is optimal

If a proposed prefix has fewer than ceil(dc/r) reports, some singleton cut is seen fewer than d times. Shift the label on that coordinate by one nonidentity element. For these two truths erase up to s differing reports and choose the common observed values on the remaining disagreements so that one truth uses at most t lies and the other at most t−1. This is possible because at most 2t−1 disagreements remain. The latter truth can mimic the former's final reply by spending one more lie, so no protocol of that size works. At prefix length ceil(dc/r) a completely fixed bank with no final correction is also insufficient: the same size bound for a fully fixed decoder requires distance d+1. This proves that a nonconstant last read is necessary in worst case, and a pair is the minimum possible width.

Archive connection: the [nonabelian pair comparison proof](heraclitus_group_pair_two_lies_exact_even_orders_20261211.md) restricts an otherwise large answer alphabet at a troublesome cut. Here the reverse happens: enough local orbit data makes every disputed report injective on the *same* unknown cluster, collapsing the shortlist before the final read.

## Replay

Exact check of the cut distance, star localization and outside-anchor condition for 360 boards spanning d=4,…,11, including odd d. It checks 261,848 cuts, including 2,727 minimum cuts. The candidate count then follows from the disjoint-match argument above. JavaScript function body:

```js
function bank(c,r,d){
 if(r===c)return Array(d).fill((1<<c)-1);
 if(r===3&&d===4){
  let E=Array.from({length:c},(_,i)=>(1<<i)|(1<<((i+1)%c))|(1<<((i+2)%c)));
  const k=Math.floor(c/3);
  for(let i=0;i<k;i++)E.push((1<<i)|(1<<(i+k))|(1<<(i+2*k)));
  if(c%3===1)E.push((1<<(3*k))|3);
  if(c%3===2)E.push((1<<(3*k))|(1<<(3*k+1))|1);
  return E;
 }
 const N=Math.ceil(d*c/r),E=[];
 for(let i=0;i<c;i++){
  let m=0;for(let j=0;j<r;j++)m|=1<<((i+j)%c);
  for(let j=Math.floor(i*N/c);j<Math.floor((i+1)*N/c);j++)E.push(m);
 }
 return E;
}
let cuts=0,minimum=0,boards=0;
for(let c=4;c<=12;c++)for(let r=3;r<c;r++)for(let d=4;d<=11;d++){
 const E=bank(c,r,d),F=(1<<c)-1;
 const stars=Array.from({length:c},(_,i)=>E.map((m,j)=>m>>i&1?j:-1).filter(j=>j>=0).join(","));
 if(E.length!==Math.ceil(d*c/r))throw Error("length");
 for(let U=1;U<F;U+=2){
  const X=E.map((m,j)=>(m&U)&&((m&U)!==m)?j:-1).filter(j=>j>=0);
  if(X.length<d)throw Error("distance");
  if(X.length===d){
   const key=X.join(","),C=stars.reduce((m,s,i)=>s===key?m|(1<<i):m,0);
   if(!C)throw Error("missing star");
   if(X.some(j=>!(E[j]&~C)||(E[j]&C)!==C))throw Error("no clean anchor");
   if((U&C)!==U&&((F^U)&C)!==(F^U))throw Error("outside disagreement");
   minimum++;
  }cuts++;
 }boards++;
}
return {cuts,minimum,boards};
```
