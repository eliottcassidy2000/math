# The same sparse defects give different exact logarithmic gauges

Use the [mixed carry theorem](https://github.com/eliottcassidy2000/math/commit/4c8dd671a6ac5d91aa3e0a0a7f22c86db16bfb1e) and the [exact Hausdorff gauge criterion](https://github.com/eliottcassidy2000/math/commit/a700dfb8ab0d96c83394a8f4d6fee93b7e517d07). The latter supplies h(8^(-n)) comparable to 1/N_n. Here we extract an explicit logarithmic gauge and exact length losses, by keeping one adjacency statistic besides the number of distinct centers. This is a support result, not an entropy result for the distribution of two subtracted samples.

Let S_n be the integer half-difference centers through depth n, highest scale first, so S_0={0} and S_{n+1}=8S_n+D. Let N=|S_n|, let A count pairs of centers at distance one, and put B=2N−A. The length of the covered set K_n, obtained by giving every center radius one in its own units, is B/8^n. Each interval has length two; each consecutive unit gap subtracts exactly one from the sum, and all other gaps produce no positive overlap.

Here are the exact transitions, with original inverse branch count used to name each alphabet:
```
two:   (B,A) -> (3B+A, 2A)
four:  (B,A) -> (8B,   B+5A)
six:   (B,A) -> (8B,   5B+3A).
```
For a proof, in each block 8a,...,8a+7 the center indicator at residue j is 1 precisely if either a∈S_n with j∈D or a+1∈S_n with j−8∈D. The indicator at the next block's first point is 1 iff a+1∈S_n because all alphabets contain 0 and lie in [-7,7]. Thus the counts of occupied centers and outgoing adjacent edges in a block depend only on the ordered occupancy pair at a,a+1. The 10 and 01 pairs each occur N−A times; 11 occurs A times. In order 10,01,11 the three local (center, adjacency) counts are (2,0),(1,0),(3,2) for two; (5,1),(4,1),(7,6) for four; and (7,5),(6,5),(8,8) for six. Inserting them gives the transitions, starting at (2,0).

A good scale (four or six) does not change the cover at all: its daughter intervals exactly tile or overlap to fill each coarse cylinder. At a two-branch defect the cover length is multiplied by (3+x)/8, where x=A/B∈[0,1). Thus each defect loses between half and five eighths of the current length. These constants are sharp: consecutive defects from the initial state have x=0, while arbitrarily many preceding six-branch scales drive x arbitrarily close to 1. If there are finitely many defects, the limiting set equals the cover directly after the last one, so this computes its Lebesgue length exactly.

**Same defect positions, different gauges.** Put defects at n=1,2,4,8,... . On every other level take either always four or always six. Between defects the update of x is respectively (1+5x)/8 or (5+3x)/8, with fixed points 1/3 and 1 and geometric convergence. If b_n counts the defects through level n, the cover length is comparable to (5/12)^b_n or (1/2)^b_n respectively. Indeed the gaps between successive defects grow geometrically, so the deviations of x just before the defects from its fixed point are absolutely summable; dividing each length multiplier by its limit gives a product converging to a positive constant. Since N≤B≤2N and b_n=log_2 n+O(1), the exact gauges, up to constant factors, are
```
four background: h(r) = r (log(1/r))^[log_2(12/5)]
six background:  h(r) = r log(1/r).
```
Each set has positive finite measure in its own gauge, Hausdorff dimension one, and zero Lebesgue length. The four-background set has zero measure in the six-background gauge; the six-background set has infinite measure in the four-background gauge, by the same criterion (or comparison of these gauges). The defect times alone therefore fail to determine the exact size gauge, even though the support dimension, density of defects, and zero-length verdict all agree.

The replay checks every prefix itinerary through depth five (363 nonempty words) using actual integer centers and covered lengths.

```js
const D=[[-7,0,7],[-7,-5,-3,-2,0,2,3,5,7],[-7,-5,-4,-3,-2,-1,0,1,2,3,4,5,7]];
const M=[[[3,1],[0,2]],[[8,0],[1,5]],[[8,0],[5,3]]];let checks=0;
function go(S,B,A,i){if(i===5)return;
 for(let j=0;j<3;j++){const T=new Set();for(const x of S)for(const d of D[j])T.add(8*x+d);
  const Q=[...T].sort((a,b)=>a-b);let a=0,g=0,w=2;
  for(let k=1;k<Q.length;k++){const z=Q[k]-Q[k-1];w+=Math.min(2,z);a+=+(z===1);g+=+(z===2);}
  const [[b0,b1],[a0,a1]]=M[j],bb=b0*B+b1*A,aa=a0*B+a1*A;
  if(bb!==w||aa!==a||bb!==2*T.size-a)throw Error(JSON.stringify([i,j,B,A]));
  checks++;go(T,bb,aa,i+1);
 }}
go(new Set([0]),2,0,0);console.log(checks);
```
