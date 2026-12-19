# Four symmetric reads can gain when root-path strengths differ

This tests the exact scope of [four-read equal-path impossibility](tree-symmetric-four-read-feedback-never-beats-three.md). Let the fair root have disjoint branches A,B,C. A and B are sibling pairs at depth two; C is one leaf at depth three, along a unary path. Every edge has the same symmetric correlation 1/2. Every fixed four-leaf bank gives Bayes success 43/64, but the following adaptive policy gives 347/512, a gain of 3/512.

Read A₁,B₁. If they agree, read A₂,B₂. Otherwise read C and then the second leaf of the branch whose first sign agrees with C. Use the Bayes decision on the transcript. Five available leaves are minimal for this four-read comparison: otherwise the fixed bank could read everything.

More generally let the paired branches have fork and terminal correlations r,s, let L=rs, p=(1+s²)/2 and M=L/p, and give C correlation c. If 0<c≤(M−L)/(1−ML), then c≤L and every fixed four-bank has accuracy [1+L(2−p)]/2. A full pair agrees with probability p independent of the root; its agreed sign has reliability M, and a disagreement contains no signal. Two full pairs yield reliability M(2p−p²). In a bank with one full pair, its agreed sign beats any opposition from the L and c singletons by the assumed inequality, and when it disagrees L dominates c. This gives the same fixed accuracy.

On the initial disagreement histories the policy uses C to pick which pair to finish. For the representative history A₁=+, B₁=−, C=+, the two absolute root likelihood differences, for A₂=+ or −, are p[(M−L)+c(1−ML)]/4 and (1−p)(L−c)/4. Symmetry gives identical contributions on the other three disagreement histories with C marked. The c=0 contribution is the same as the continuation without feedback, while the c term adds c(s²−L²)/4 to Bayes success. This is positive. The limit r→1 with s fixed and c at its admissible upper endpoint makes c/L→1, though the gain also tends to zero. The change from equal root paths can thus be arbitrarily small.

Independent exact replay of all 512 edge-sign patterns in the uniform-edge example:
```js
const parents=[0,1,1,0,4,4,0,7,8],leaves=[2,3,5,6,9];
function accuracy(policy){
 const w=new Map();
 for(let root=0;root<=1;root++)for(let mask=0;mask<512;mask++){
  const bits=[root];let weight=1;
  for(let i=0;i<9;i++){const flip=mask>>i&1;bits.push(bits[parents[i]]^flip);weight*=flip?1:3;}
  const t=policy(bits).join(","),m=w.get(t)??[0,0];m[root]+=weight;w.set(t,m);
 }
 return [...w.values()].reduce((a,b)=>a+Math.max(...b),0);
}
const fixed=leaves.map((_,j)=>accuracy(v=>leaves.filter((_,k)=>k!==j).map(k=>v[k])));
const adapt=accuracy(v=>v[2]===v[5]?[v[2],v[5],v[3],v[6]]:[v[2],v[5],v[9],v[v[2]===v[9]?3:6]]);
const den=2*4**9;
if(fixed.some(x=>64*x!==43*den)||512*adapt!==347*den)throw Error("replay");

```
This does not contradict the equal-path theorem, nor show the adaptive policy is optimal in every unequal-path geometry.
