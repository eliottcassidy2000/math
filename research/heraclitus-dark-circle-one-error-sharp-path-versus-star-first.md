# One-error adaptive pair reads: a fixed path loses nothing; a fixed star costs linearly

[Cauchy's ear construction](https://github.com/eliottcassidy2000/math/blob/90510b08b74242fdc8629adf0ddb56cd81161216/research/cauchy-dark-circle-adaptive-one-error-all-sizes-ear-construction.md) attains the one-lie counting bound for every number r≥4 of unresolved dark-circle labels after a clean anchor. Here the question is which noisy comparisons that can be run in a **single fixed first batch** preserve that optimum.

Let m=r−1. Query the m pairs of a prescribed spanning path or a prescribed spanning star on the unresolved labels first, before observing any answers. (This star is distinct from the already clean geometric-anchor reads.) No physical pair is reread. The sharp worst-case number of **additional** queries is:
```
path: least K with r+K ≤ 2^K;
star: ceil((r+2)/2).
```
Thus the same number of initial bits leaves either logarithmic or linear repair work. At five unresolved labels the path needs three more pairs and the star needs four. The completely fixed, error-free reading problem is not involved.

## What the batch leaves

Gauge by the provisional bits inferred from the initial tree so that all its answers are zero. If one initial edge was wrong, the true discrepancy is the cut of that edge (up to common reflection), and the lie is spent. Otherwise the zero pattern is true and one future answer may still be wrong. This normalization works for any initial transcript. In particular any continuation of depth K must reserve K+1 transcripts for the zero pattern, and one each for the m cut hypotheses: 2^K≥r+K.

## Path: an optimal continuation after every path edge has already been read

Divide the path edges into consecutive blocks. At the j-th block check use up to 2^(K−j)−1 still-unchecked edges, taking greedily from left to right and stopping once all are included. Their total capacity is 2^K−K−1≥m. Compare the observed XOR along the block against a chord connecting its endpoints. A passed check certifies all current block edges: an earlier passed block cannot contain a wrong edge, and a wrong edge here would force a discrepancy unless the chord itself were also wrong. A failed check spends the error and leaves exactly the block's u path edges and its checking chord as the u+1 candidate sources.

- For u≥3, the block and checking chord form a cycle. A probe chord splits the surviving fault candidates by membership in one of its two cyclic arcs. The surviving candidates always occupy one consecutive arc. Choose half of that arc; if a one-edge half occurs, extend it by one adjacent excluded edge so the probe is not itself a cycle edge. A previously queried probe is constant on surviving candidates and hence is never needed for a split. Earlier block checks lie outside this cycle. In at most ceil(log₂(u+1))≤K−j fresh reads the culprit is identified.
- For u=2, the cycle is a triangle. Choose one external path vertex. If it lies to the right, probe from it to the middle and then (if necessary) the left endpoint; if it lies to the left, probe to the middle and then to the right endpoint. The answers split the three fault locations in at most two reads: the added external segment has no possible fault after the mismatch. These pairs were not queried on the original path or as earlier checks, since they span at least two edges and touch a new block vertex.
- A singleton block can occur only after a verified prefix with at least two edges: r≥4 implies K≥3, hence the greedy first block has at least three. To check a singleton, use a chord from one vertex behind its left endpoint to its right endpoint, comparing the observed XOR along both path edges. On failure probe the right endpoint from two vertices behind the left endpoint. Its known prefix makes that a clean test of the singleton, using a fresh pair.

After correcting an erroneous initial edge, or identifying a checking chord as the culprit, the batch already recovers every label. The first failure at j uses at most j+ceil(log₂(u+1))≤K additional reads; if none fails, every block has been certified. This is an alternative to introducing new vertices adaptively in the ear construction. It gives a parallel first batch of r−1 arbitrary prescribed path pairs, after which the minimum number of remaining queries is still the transcript bound.

## Star: exact cost of reducing every fault to a leaf

Fix the star center as the sign reference. The m spent-lie candidates become exactly the m possible single flipped leaves. Every allowed extra query is a leaf pair and tests membership in those two leaf labels.

For the lower bound, follow the all-zero extra transcript. After j−1 comparisons only the untouched leaves and zero can still be present. If the next pair touches a new leaves, with a∈{0,1,2}, its opposite answer would leave a+1 genuinely distinct possibilities: each of those new leaves, or zero with the sole lie on that query. With k total allowed extras, this forces a≤min(2,2^(k−j)−1). All m leaves must have been touched by the end, so m≤2(k−2)+1=2k−3.

Attainment: pair off untouched leaves. If their first comparison is nonzero, distinguish the two candidate leaves and zero with at most two fresh pairs using a third leaf as reference; the reference is necessarily correct on that branch. Otherwise both leaves are certified. For an odd final singleton, pair it with a certified leaf; a nonzero answer is resolved by querying the singleton with a different certified leaf. These probes never reread a pair. With even m the last pair leaves two spare probes; with odd m the last singleton leaves one, giving ceil((m+3)/2) exactly. The star's disadvantage is the number of previously untouched fault locations a chord can test, not a loss of diagnostic precision in the original tree.

## Replay (JavaScript)

The constructive path protocol below was checked for every possible single wrong-query index plus no lie, for r=4,…,180 (17,492 executions). After gauging by the initial path, setting all true side bits to zero loses no generality for these executions: choices use only residual parities and query indices, which commute with XOR re-gauging.
```js
function budget(r){let k=0;while(2**k<r+k)k++;return [k,r-1+k];}
function decode(r,ask){
 const [k,D]=budget(r), used=new Set(),cum=[0];let q=0, repair=-1;
 function read(i,j){if(i>j)[i,j]=[j,i];const e=i*r+j;if(i===j||used.has(e))throw Error("repeated "+e);used.add(e); if(++q>D)throw Error("budget");return ask(i,j,q);}
 for(let i=0;i<r-1;i++)cum.push(cum[i]^read(i,i+1));
 const residual=(i,j)=>read(i,j)^cum[i]^cum[j];
 for(let j=1,a=0;a<r-1;j++){
  const u=Math.min(r-1-a,2**(k-j)-1), b=a+u;
  if(u<1)throw Error("capacity");
  if(residual(u===1?a-1:a,b)){
   if(u===1){if(residual(a-2,b))repair=a;break;}
   let C=Array.from({length:u+1},(_,i)=>a+i); // b labels the check chord, not a path edge
   const divide=(i,j)=>{let side=v=>v>=i&&v<j,z=residual(i,j);C=C.filter(v=>side(v)===!!z);};
   if(u===2){
    if(b<r-1){divide(a+1,b+1);if(C.length>1)divide(a,b+1);}
    else {divide(a-1,a+1);if(C.length>1)divide(a-1,b);}
   }else while(C.length>1){
    let ix,jx;
    loop:for(let i=a;i<b;i++)for(let h=i+2;h<=b;h++){
     if(i===a&&h===b||used.has(i*r+h))continue;
     const s=C.filter(v=>v>=i&&v<h).length;
     if(Math.abs(2*s-C.length)<=1){ix=i;jx=h;break loop;}
    }
    if(ix===undefined)throw Error("no split");divide(ix,jx);
   }
   if(C.length!==1)throw Error("nonunique");
   if(C[0]<b)repair=C[0];break;
  }
  a=b;
 }
 return {x:cum.map((u,i)=>u^Number(repair>=0&&i>repair)),q};
}
for(let r=4;r<=180;r++)for(let t=0;t<=budget(r)[1];t++){
 const out=decode(r,(i,j,q)=>Number(t===q));
 if(out.x.some(Boolean))throw Error([r,t]);
}
```
