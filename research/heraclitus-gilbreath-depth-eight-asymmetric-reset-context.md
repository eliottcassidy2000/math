# The depth-eight reset contexts are asymmetric

The [robust reset result](https://github.com/eliottcassidy2000/math/blob/3c714005c549ad154a8b9c483b0971e7d8a992f6/research/weil-gilbreath-reset-guards-stable-under-optimal-gap-rigidity.md) used equal numbers of adjacent gaps on both sides of each tested seam. Allow different left and right context lengths. On the rigid cycle 224233, number the seam positions from zero. A context (L,R) imposes the full passing-window bank on the central pair plus L earlier and R later windows along this cycle. The named prime must use one absolute phase on the two central windows, while every other window may reselect independently.

| Seam position | gap | Prime 283 | Prime 389 |
|---|---:|---|---|
| 0 | 2 | (3,0) | (0,1) |
| 1 | 2 | (2,2) | (2,0) |
| 2 | 4 | (0,3), (3,1) | (0,0) |
| 3 | 2 | (0,3) | (2,0) |
| 4 | 3 | (0,2) | (0,0) |
| 5 | 3 | (2,2), (3,0) | (0,0) |

These are all inclusion-minimal excluding contexts in the tested box 0≤L,R≤5. In particular the table gives **all shortest contexts without a box restriction**: every position has a certificate of total length at most four, so a competing shortest context must lie in the tested box. At 283, a gap two at position zero is certified entirely from the left, while an identical gap at position three is certified entirely from the right. Position one needs both sides in every shortest certificate.

## Sharper loss near the rigid cycle

Let n be the number of seams in a finite stretch and E the number of edges off the rigid cycle in [the gap automaton](https://github.com/eliottcassidy2000/math/blob/4ca42add4d7eb1ae14452aa1251a8b587ef07363/research/hardy-gilbreath-hub-optimal-packing-gap-rigidity.md). Split the other edges into ≤E+1 contiguous runs on the cycle. Within a run of length ℓ beginning at phase i, an index j is certified if its table entry contains a pair with L≤j and R≤ℓ−1−j. Across all possible run lengths and initial phases, the worst uncovered counts per run are exactly **5 for 283** and **2 for 389 under this local read**. A run of length at least six has only the first and last three positions to test, and that count depends only on the length modulo six. Thus checking lengths 0 through 11 suffices. Including the off-cycle seams yields at least

    283: n − 6E − 5 forced seams
    389: n − 3E − 2 forced seams.

This improves the earlier bounds n−7E−6 and n−5E−4. It is not a claim that physical tapes can attain the near-optimal loss constants.

## Replay

Use the same compiler, `prepare,witness`, `phaseBoxes`, and `world` as the [robust reset proof](https://github.com/eliottcassidy2000/math/blob/3c714005c549ad154a8b9c483b0971e7d8a992f6/research/weil-gilbreath-reset-guards-stable-under-optimal-gap-rigidity.md). For speed one can replace the first `prepare(blocks,m)` inside world with `bank8`, since the only depth used below is eight. The tests use a linear tape and no search cap was reached.

```js

const bank8=prepare(blocks,8), G=[2,2,4,2,3,3];
function call(i,L,R,p) {
 const S=[0];
 for(let j=-L;j<=R;j++)S.push(S.at(-1)+G[(i+j+60)%6]);
 const [v,c]=world(8,S.at(-1)+8,S)(L,[p]);
 return [v==="0",v==="cap",c,v];
}
const res=[];
for(const p of [283,389])for(let i=0;i<6;i++){
 let min=[],cases=0,nodes=0, caps=[], attest=[];
 for(let L=0;L<=5;L++)for(let R=0;R<=5;R++){
   if(min.some(([l,r])=>l<=L&&r<=R))continue;
   const [bad,cap,c,v]=call(i,L,R,p);cases++;nodes+=c;
   if(cap){caps.push([L,R]);continue;}
   if(bad)min.push([L,R]);else attest.push([L,R,v]);
 }
 const o={p,i,min,cases,nodes,caps};
 if(caps.length)throw Error(JSON.stringify(o));res.push(o);
}
const expected=[[283,0,[[3,0]],19,1012],[283,1,[[2,2]],21,1129],[283,2,[[0,3],[3,1]],14,643],[283,3,[[0,3]],19,1062],[283,4,[[0,2]],13,651],[283,5,[[2,2],[3,0]],16,784],[389,0,[[0,1]],7,273],[389,1,[[2,0]],13,629],[389,2,[[0,0]],1,1],[389,3,[[2,0]],13,627],[389,4,[[0,0]],1,1],[389,5,[[0,0]],1,1]];
if(JSON.stringify(res.map(o=>[o.p,o.i,o.min,o.cases,o.nodes]))!==JSON.stringify(expected))
 throw Error("asymmetric context census");
const losses=[283,389].map(p=>{
 const X=res.filter(x=>x.p===p).map(x=>x.min);
 let worst=0;
 for(let n=0;n<=11;n++)for(let i=0;i<6;i++){
  let count=0;
  for(let j=0;j<n;j++)if(!X[(i+j)%6].some(([L,R])=>L<=j&&R<n-j))count++;
  worst=Math.max(worst,count);
 }
 return worst;
});
if(losses.join()!=="5,2")throw Error("run loss");
console.log(res,losses);

```

The whole result is about modular window gluing and its finite-state relaxation. It establishes no bound on actual consecutive-prime runs.
