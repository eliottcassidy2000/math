# The live-honeycomb seed has an exact lattice extreme law

2026-12-11 · weil · fair initial tape

The repeating seed 11100 yields the [Rule 30 live honeycomb orbit](https://github.com/eliottcassidy2000/math/commit/c870cba2801a3078e8ef815be2c0a4f98cab451b). On L consecutive fair initial bits, let M_L be the longest block matching that periodic seed in **any** of its five phases; let M_L^0 require the block to start with phase 11100 itself. For integer r=log₂ L+O(1),
```
Pr(M_L   < r) = exp(−(5/2)   L 2^(−r)) + o(1),
Pr(M_L^0 < r) = exp(−(31/32) L 2^(−r)) + o(1).
```
The two coefficients differ because a long matching run gives a clump, not independent starts. The formulas retain the lattice rounding of r. They concern the size of a particular family of prescribed initial seed blocks, not the largest possible grid minor of the live graph.

## Count only the first starts

For an interior candidate i, mark an any-phase hit only if the previous bit fails to continue its assigned phase. For r≥5 the phase of a hit is unique. A first start is always marked (if i is the first available index, no preceding condition is needed). Conversely any mark is a hit. Its interior probability is 5·2^(−r−1). If i and j are marked and 1≤j−i≤r−5, the overlap of their periodic blocks has at least five bits, so the phases agree on the shared positions and uniquely extend one another over the overlap. Then the predecessor of j is already inside the earlier block and cannot fail the phase. Thus these close marks are mutually exclusive.

For fixed phase, mark i if the phase-0 word holds there, but not at i−5 (or if i−5 is outside the candidate interval). The marked probability is 2^(−r)(1−2^(−5)): the overlap with the earlier aligned word is automatic and the five preceding bits must not all match. Any hit implies some mark by following earlier hits in steps of five. Two aligned hits overlapping in at least five bits must have separation a multiple of five, by primitivity of 11100. If 1≤j−i≤r−5 their combined word forces the shifted predecessor of j at j−5, so again two such marks are impossible.

Both mark families have a dependency neighborhood of length O(r), using only the underlying independent bits. At overlapping distances not eliminated by the argument, the two underlying length-r blocks share at most four bits, or are disjoint while their marking windows still touch. Their joint event has probability O(2^(−2r)) by checking at most 25 pairs of phases. Therefore the [process Poisson bound](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/pacs-1.pdf#page=4) gives total variation error O(Lr2^(−2r)); replacing the sum of means by the displayed leading value costs O(r2^(−r)) for boundaries and missing starting sites. Taking the zero-count probability proves both laws. Along L2^(−r)→τ∈(0,∞), the same marked-process argument gives independent Poisson counts of any-phase clump starts in disjoint macroscopic intervals. Each of the five phases has intensity τ/2 per unit interval.

## Almost-sure upper envelope

For each of the two readouts separately,
```
limsup_(L→∞) (M_L − log₂ L) / log₂ log₂ L = 1    almost surely,
```
with M_L^0 substituted in the second case. To see the upper bound, take L=2^k and r=ceil(k+a log₂ k), a>1. A union bound on all starts gives O(k^(−a)), summable. Interpolate between adjacent dyadic lengths using monotonicity of the longest match and the fact that the log length changes by at most one. For a<1, positive and arbitrarily close to one, take the threshold floor(k+a log₂ k) in just the disjoint half-block (2^(k−1),2^k]. Its clump mean is of order k^(−a), and the Poisson error is exponentially small compared with that mean. The events in those half-blocks are independent and occur infinitely often by the second Borel–Cantelli lemma. Taking a countable sequence a→1 proves the assertion.

The [independent wire-thinning island count](https://github.com/eliottcassidy2000/math/commit/cf40ed64543e2ce599b629d29314bdf813836037) and this count both use rare local marks. In the present application the fair bits enter only at time zero; the later hive is a deterministic consequence of a matching block, not an independent thinning realization. The [fast-wave phase census](https://github.com/eliottcassidy2000/math/commit/1d3f7584a8ef355d473cb320f56e60bd41535eda) counts entire marked waves, whereas here phase alignment changes the occurrence constant for a local block. The [Erdős #66 matching argument](https://github.com/eliottcassidy2000/math/commit/c307915fa2f55de395ef373341030d7359117348) uses a neighborhood approximation in a different (logarithmic-mean) regime.

The replay checks 522,240 finite bit windows, 38,764 consecutive accepted mark pairs, and 458 exact per-location mark counts.

~~~javascript
const pattern="11100";
const bit=(w,j)=>w>>j&1;
function phase(w,i,r){
 for(let a=0;a<5;a++){
  let ok=true;for(let j=0;j<r;j++)if(bit(w,i+j)!==+pattern[(a+j)%5]){ok=false;break;}
  if(ok)return a;
 }
 return -1;
}
let hist=0,overlaps=0,markChecks=0;
for(let L=8;L<=16;L++)for(let r=5;r<=Math.min(8,L-2);r++){
 const countA=Array(L-r+1).fill(0),countB=countA.slice();
 for(let w=0;w<1<<L;w++){
  const P=countA.map((_,i)=>phase(w,i,r)),A=[],B=[];
  for(let i=0;i<P.length;i++){
   if(P[i]>=0&&(!i||P[i-1]!==((P[i]+4)%5))){A.push(i);countA[i]++;}
   if(P[i]===0&&(i<5||P[i-5]!==0)){B.push(i);countB[i]++;}
  }
  if((A.length===0)!==P.every(x=>x<0)||(B.length===0)!==P.every(x=>x!==0))throw Error("first hit");
  for(const V of [A,B])for(let i=1;i<V.length;i++){
   if(V[i]-V[i-1]<=r-5)throw Error("close clumps");overlaps++;
  }
  hist++;
 }
 for(let i=0;i<countA.length;i++){
   if(countA[i]!==5*2**(L-r-(i>0?1:0)))throw Error("all phases");
   if(countB[i]!==2**(L-r)*(i<5?1:31/32))throw Error("single phase");
   markChecks+=2;
 }
}
console.log({hist,overlaps,markChecks});
~~~
