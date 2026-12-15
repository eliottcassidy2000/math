# Seven named reads in two batches at the mod-192 Gilbreath guard

**FINITE-EXACT** for the marked 545-placement synthetic lift fiber, with repeated named reads allowed and one arbitrary wrong reply. Inherit [the mod-192 fixture and aggregate checksum](https://github.com/eliottcassidy2000/math/blob/ca1a4265a31628080a648e65857e6e64c394c73f/research/gilbreath_288_mod192_one_checksum_exact_hot_support.md) and [the six fully adaptive / twelve fixed comparison](https://github.com/eliottcassidy2000/math/blob/8dfd9aedf4f5763fe1b0799274857bf81f4626f3/research/gilbreath-288-mod192-one-lie-named-label-six-reads.md). **Exactly seven** are needed if the answers are delivered in two batches. This does not change the guard or prove an infinite prime-wall bound.

## Reduction to an interval covering problem

Call the ordered bands 0 through 4; their verdicts alternate. Cut i (i=0,1,2,3) tests whether the band is at most i. On the complete five-band quotient use the actual named offsets −136, −135, +103, +104. On the five representatives from the predecessor every named raw query is either one such cut or constant. Constants cannot help a worst-case lower bound: fix their answers truthful; any final batch responding to that branch still has to separate the other replies. Decode an off-alphabet raw reply to either possible boolean value; this cannot increase the number of lies.

Write a_i for the counts queried in the first batch and y_i for the numbers of yes replies. The number of mismatches for band j is
```
d_j = Σ_{i<j} y_i + Σ_{i>=j} (a_i-y_i).
```
For each survivor j, the error radius in the second batch is t−d_j, where t is the total allowed lies. Opposite-survivor pair j<k must have disjoint Hamming balls about its second-batch truthful words. Equivalently,
```
Σ_{j<=i<k} b_i >= 2t+1−d_j−d_k,
```
where b_i counts the repeats in that batch. This is exact: if two balls intersect, that second transcript is ambiguous, and if no opposite balls intersect, any feasible truth candidate has the same verdict. Counts y_i suffice, since permuting the order of replies to repeated copies changes no radius. The right-hand side is positive on survivor pairs.

Minimize Σ b_i by processing interval constraints by increasing right endpoint k−1 and adding each deficit at that endpoint. Exchange proof: maintain an optimum containing the already placed copies. If the interval is short of r copies in that partial selection, the remaining optimum contains at least r in the interval. Move r of those to its right endpoint. Previously processed constraints are covered by the partial selection, so no loss there; any unprocessed interval containing a moved copy and ending no earlier still contains the replacement. This proves the greedy rule even with repeated copies and unequal radii.

## Exact two-batch ledger

For each first-batch size 0 through 6, minimized worst second-batch sizes are respectively **12, 9, 6, 5, 3, 3, 2**. No budget of six survives. Seven is attained by querying the two middle cuts twice each. With row and column indexed by the two yes counts 0,1,2, the exact second-batch cost table is
```
3 2 0
1 0 2
0 1 3
```
The only first-batch multiplicities attaining total seven (in low-to-high cut order) are (0,2,0,2), (0,2,2,0), (2,0,2,0), ignoring constant probes. The complete 543-good-set fixed scheme needs repeats: a pair of consecutive placements straddles a verdict boundary at just one named offset.

The same seven-read optimum holds with genuinely fresh labels on [the maximal 535-good promise](https://github.com/eliottcassidy2000/math/blob/2820bf7202db04abd708090baabf8802caaddc4d/research/gilbreath-288-edge-toll-mod164-and-fresh-guard-frontier.md). For the lower bound take representatives −138,−135,−132,104,107; every physical threshold still reduces to one of the same four cuts or a constant. For the upper bound the intersecting promise gives three distinct physical labels for each cut, and no reserved cut needs more than three total copies: any still-surviving opposite pair straddling cut i has d_j+d_k≥a_i, so its second demand is at most 3−a_i. The latest-point greedy assignment likewise uses at most 3−a_i at i, since every demand ending there is at most that value. Thus the seven-read schedule really can use distinct physical labels on its entire promised domain. The eight removed good placements are not promised against a lie.

## Extension to more errors

For t=0,…,6 the exact two-batch total budgets are 3, 7, 11, 16, 21, 25, 30. For every t≥1 there is a two-batch upper bound ceil((14t+5)/3). To see it, query the two middle cuts a times each, with a>t and a≤2t+1. Let L and R be the mismatch counts shared by the two left or right outer bands, and M the middle mismatch count. Then L+R=2a, both L+M and R+M are at least a, and at most one outer group survives. If just that group survives its internal boundary uses at most 2t+1 reads. If that group and the middle survive, take the group to be left; the second batch needs at most 4t+2−3L−M ≤6t+2−3a, since L≥a−t. By choosing truthful first replies from a left band we attain the first bound; if a≤2t, the second is attained at L=a−t,M=t. For a=2t+1 the second bound is smaller than the first and no simultaneous survival is needed. Thus the total for this symmetric opening is max(2a+2t+1,6t+2−a), minimized by choosing the better of the allowed floor and ceiling of (4t+1)/3 to give the stated upper bound. No unrestricted formula for all t is claimed.

The novel map is from a left-to-right raw registration problem to an interval multicover, not a replacement for the arithmetic fiber calculation. It keeps error-corrected verdicts and discards exact placements. One arbitrary aggregate checksum and one named label are different probe alphabets. The aggregate uses the four endpoint labels of the two failing singleton gaps: in the threshold basis its two singleton indicators have four distinct jumps, so no linear combination of fewer named labels reproduces that checksum bit on the complete fiber. Fixed repetitions model adversarial errors, not a prime or probabilistic error law.

## Replay (Node.js or any recent JavaScript engine)
```js
function second(a,y,t) {
 const d=Array.from({length:5},(_,j)=>a.reduce((s,v,i)=>s+(j<=i?v-y[i]:y[i]),0));
 const b=[0,0,0,0];
 for(let k=1;k<5;k++) if(d[k]<=t) for(let j=k-1;j>=0;j-=2) if(d[j]<=t)
 b[k-1]+=Math.max(0,2*t+1-d[j]-d[k]-b.slice(j,k).reduce((x,y)=>x+y,0));
 return b.reduce((x,y)=>x+y,0);
}
function value(a,t,limit=Infinity) {
 const y=[0,0,0,0];let m=-1,w;
 function go(i){if(i===4){const s=second(a,y,t);if(s>m){m=s;w=[...y];}return;} for(let l=0;l<=a[i]&&m<=limit;l++){y[i]=l;go(i+1);}}
 go(0);return [m,w];
}
function search(t){
 let best=4*(2*t+1), opts=[];
 for(let a=0;a<=2*t+1;a++)for(let b=0;b<=2*t+1;b++)for(let c=0;c<=2*t+1;c++)for(let d=0;d<=2*t+1;d++){
  const n=a+b+c+d;if(n>best)continue;
  const x=[a,b,c,d], [m,w]=value(x,t,best-n);
  if(n+m<best){best=n+m;opts=[];} if(n+m===best)opts.push([x,m,w]);}
 return [t,best,opts];
}
const expect=[3,7,11,16,21,25,30];
for(let t=0;t<expect.length;t++)if(search(t)[1]!==expect[t])throw Error("two-batch total");
const mins=[];
for(let n=0;n<7;n++){
 let best=Infinity;
 for(let a=0;a<=n;a++)for(let b=0;b<=n-a;b++)for(let c=0;c<=n-a-b;c++)
  best=Math.min(best,value([a,b,c,n-a-b-c],1)[0]);
 mins.push(best);
}
if(mins.join()!=="12,9,6,5,3,3,2")throw Error("first-batch ledger");
if(JSON.stringify(search(1)[2].map(row=>row[0]))!=="[[0,2,0,2],[0,2,2,0],[2,0,2,0]]")
 throw Error("optimal openings");
console.log(mins,expect);
```
A first-batch multiplicity above 2t+1 never improves separation. At 2t+1 copies, surviving bands cannot disagree on that cut; for any larger-bank strategy, simulate its extra first replies by truthful majority, which introduces no further errors. Thus capping first multiplicities costs nothing in the search.
