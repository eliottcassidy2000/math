# The two 60-word elliptic optima sectors are the same signed cube subset

**Exact finite equivalence, not an arithmetic or marked-coordinate identification.**
The two sector polynomials P and Q in [the pair-distance law](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md) are identical, not merely equal in variance. The fixed cube isometry below preserves every pair distance simultaneously, single-bit reconfiguration, and the antipodal involution. It transports the sector graph in [Nemenyi's calculation](https://github.com/eliottcassidy2000/math/blob/4fc082f66ebed3b7e4f9014e6fe567f4c513e472/research/nemenyi-elliptic-level11-optimum-local-move-graph.md) to the disjoint corner. The original coordinate names and arithmetic operators need not agree.

Use the disjoint corner bit numbering i=2b+a from [the signed-cycle certificate](https://github.com/eliottcassidy2000/math/blob/fba8ead681dcb0e62203250ec4be984eaf179474/research/elliptic-level11-weighted-optimal-orientation-degeneracy.md). Write I for the 60 interval words with lengths 9,10,11 on Z/20 and C for the corner. Put B=(9,6,5,2,1,8,7,4,3,0). Let pi permute bit positions by pi(i)=B[i mod 10]+10 floor(i/10). In least-significant-bit-first order the map is

    F(w) = 555550 XOR pi(w XOR 1023).

Then F(I)=C. In particular both 3,600-comparison polynomials are exactly the listed Q polynomial. In the H=C5 and H=trivial formulas the second sector polynomial can therefore be replaced by a second copy of P(z^3).

## How the chart is found

The twenty degree-four words in the corner's one-bit graph form a cycle if joined when they have two common neighbors. Starting at 555550 and taking the neighbor 30750, the coordinate pairs flipped on successive coarse edges are (B[j],B[j]+10), j modulo 10. In the interval graph the twenty degree-four words have length ten and consecutive starts flip (j,j+10). Each of the two common neighbors flips one of those two coordinates. Match the initial vertices and transport these coordinate pairs: this gives the displayed affine signed permutation, with individual swaps inside any mapped pair immaterial. The following exhaustive certificate verifies the sets directly without relying on a graph-isomorphism heuristic.

```js
const edges=[1,3].map((d,k)=>Array.from({length:20},(_,i)=>{
  const a=i%2,b=i>>1;
  return [2*((b+(k?1:4))%10)+(a+d)%2,((a+d)>>1)&1];
}));
const cycles=[], seen=new Set();
for(let i=0;i<20;i++)if(!seen.has(i)){
  let v=[],j=i; while(!seen.has(j)){seen.add(j);v.push(j);j=edges[0][j][0]}
  cycles.push(v);
}
const assignments=cyc=>cyc.flatMap((_,defect)=>[0,1].map(first=>{
  let word=0,x=first;
  cyc.forEach((i,j)=>{word|=x<<i; x^=edges[0][i][1]^(j===defect?1:0)});
  return word;
}));
let count=0; const words=[];
for(const a of assignments(cycles[0]))for(const b of assignments(cycles[1])){
  const w=a|b;
  const loss=edges[1].reduce((t,[j,s],i)=>t+(((w>>i)^(w>>j)^s)&1),0);
  if(loss===2){count++; words.push(w);}
}
if(count!==60)throw Error(count);


const b=[9,6,5,2,1,8,7,4,3,0], intervals=[];
function F(w) {
  let out=555550;
  for(let i=0;i<20;i++) if(((w^1023)>>i)&1)
    out^=1<<(b[i%10]+10*Math.floor(i/10));
  return out;
}
for(let l=9;l<=11;l++)for(let j=0;j<20;j++){
  let w=0;for(let k=0;k<l;k++)w|=1<<((j+k)%20);
  intervals.push(w);
}
const ref=new Set(words), image=new Set(intervals.map(F));
if(ref.size!==60 || image.size!==60 || [...image].some(w=>!ref.has(w)))
  throw Error("sector isometry");
```

## Reconfiguration versus Hamming distance

The common graph is the 20-cycle with each edge replaced by two parallel paths of length two. Each coarse step changes coordinate pair (j,j+10). For a shortest coarse route of length less than ten, an edge pair cannot repeat; count the occupied endpoint steps too, using the shorter direction between their edge positions. This gives a Hamming geodesic except for interior vertices of opposite edges. For those opposite edges the graph distance is 20. Of the two possible destinations at the opposite edge, one is the complement (Hamming 20) and the other has Hamming 18: the two endpoint flips cancel on one coordinate instead of changing both. Thus exactly 20 unordered pairs have a two-step detour. For center-center and center-interior pairs one can always choose a route using distinct pairs (at most ten); two distinct interiors on the same edge have distance two by either center. After taking the antipodal quotient of this **single sector**, the detours disappear: the opposite-edge destination class has a lift on the source edge, and elsewhere a lift realizing minimum folded Hamming distance admits a geodesic. Do not apply this single-factor folding independently when the full board identifies only simultaneous reversal.

## Three archive routes, and the limit of the transfer

* [Circular-run contraction](https://github.com/eliottcassidy2000/abstract-structures/blob/34ec11740affb68b230cc629a5d9a6d294a8be17/abstract-concepts/circular-run-contraction-and-boundary-budget.md) suggests remembering the two boundaries, not the histogram. Here both boundary orders give the parallel paths; contraction alone would lose which bit moved first.
* [Signed-class complements](https://github.com/eliottcassidy2000/math/blob/a8084eb22eced4d67635869ea7b7910f888c7e75/research/project11_signed_class_coset_exact_complement_obstruction_20261215.md) motivate checking that this isometry commutes with complement, and keeping single-factor folding distinct from simultaneous board reversal.
* [Gilbreath's named dyadic first mismatch](https://github.com/eliottcassidy2000/abstract-structures/blob/1c742eda66fcd91759c2c600b1e818e1452ed1a5/cards/marked-ray-escape/gilbreath-dyadic-shift-first-mismatch.md) asks for an operator check, not merely a Hamming check. On a cyclic twenty-bit model the permutation does not commute with the Rule-90 stencil R=S+S^{-1}: the input neighbor pair {19,1} of source 0 maps to {10,6}, whereas the native neighbors of pi(0)=9 are {8,10}. For F take differences of inputs so its XOR translation cancels. The marked read can be transported only with the conjugated stencil pi R pi^{-1}; there is no transfer to the native consecutive-prime wall or to its conjecture.
