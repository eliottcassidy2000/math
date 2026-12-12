# Actual thirds ambiguities through 851 edits must move whole 27-point cells

The [842-edit guarantee](https://github.com/eliottcassidy2000/math/commit/81ccacc6dd1d1ebd705f83bfaaf700fb1a2e84c1) is sharp for the [synthetic component-aware template](https://github.com/eliottcassidy2000/math/commit/85ada9766343bbd6e879c213a44fff1b03af913d). The actual cancellation graph has a finer necessary constraint. In a common observation within **851 incident edits per vertex** of two clean explanations, the second explanation cannot split any 27-point cell of the first actual cancellation graph. A cell is an orientation shore intersected with one side of one sparse component. Every split shore must split exactly **864/864**. If all eight shores split, the two residual component partitions and their bipartitions must agree even if not supplied. This is a restriction on a potential ambiguity, **not** a new unconditional uniqueness radius.

## An exact local spectral certificate

Each 432-point sparse component has 27 points in each shore on each of its two sides. For every one of the 56 nonpartner pairs across those sides, form the 27-by-27 complement C of its sparse edge block. Its row and column sums are six. Exact integer multiplication gives
```
(CCᵀ)² = 9 CCᵀ + 36 J .
```
The nonconstant singular values are therefore 0 or 3. The matched zero blocks are excluded from this certificate. All components can be identified with one component by the orientation-preserving correspondence in the [integer decomposition](https://github.com/eliottcassidy2000/math/commit/971f9994ba5854dbe09728e15de906c40c22f62f).

## Rescue blocks forbid splitting a cell

Use m=1728, b=21, r=147 and let t be the allowed distance to each clean graph. Distinct clean explanations have at least m+r−t common neighbors per vertex. As in the original argument, positive shore-overlap cells have size at least m−r−t, so the overlap chart is two-sparse. The sharpened bound raises this to m−t−b for each occupied cell in a split shore, and caps the size at t+b.

Suppose a thin cell in old shore A splits between new shores C and C′. Let B be A's old partner and D the new partner of C. Column D contains B and exactly one other old shore E. The necessary old residual rescue from a vertex of A∩C uses only E∩D. Its size is at least
```
q = m − t − |B∩D| .
```
Indeed each of the two dense/residual rescue counts is at most b and, with x and y the two counts, the common-neighbor bound is |B∩D|+r+min(x,y). Reciprocally, a vertex of E∩D must have at least (s=|A∩C|-t) old residual neighbors in A∩C: its own partner overlap is the other cell of column C and has size m−|A∩C|. With paired thin cells on the two residual sides, these lower bounds apply to their induced sparse rectangle. The opposite split C′ requires thresholds (q'=m-2t-q) and (s'=m-2t-s), since both pairs of complementary overlap cells sum to m.

Write x for the number of old thin-cell vertices in A∩C, so the complementary group has size 27−x. For the partner rescue group choose its size y, with q≤y≤27 and x≥s. The number of complement edges is at most min{x(y−q), y(x−s)}. On the other hand the spectral certificate gives the lower bound
```
(6xy − 3√[x(27−x)y(27−y)])/27.
```
Apply this to both groups with x and 27−x, respectively. At t=851, q and s range from 5 to 21, with complements obtained by subtracting from 26. The integer inequality test in the replay finds **no** split x from 1 to 26. This proves the result at 851 and hence at smaller distances. The same relaxation leaves 52 surviving triples at 852; these are not evidence that any ambiguity exists there.

Each split overlap cell is therefore a multiple of 27 in [856,872], hence exactly 864. If all eight shores split, subtract at most 42 rescue edges and 864 common dense neighbors from the common-neighbor lower bound. The two residual graphs share at least 118 edges per row. On each old component this common bipartite graph has minimum degree 118 on sides of size 216, so it is connected. The second residual graph must use those same 432-vertex component sets and bipartitions. This reduces an all-split search below 852 to permutations of eight whole cells on each component side, rather than arbitrary vertex assignments.

## Archive connections

- [Paley skew-doubling exceptions](https://github.com/eliottcassidy2000/math/commit/f0abaf9bdcfa7aa43a1a4a84322c60dada02d3e8) suggested testing local block structure beyond degrees. Here the 6-regular complement's nonconstant singular norm controls the rescue rectangles.
- [Even/odd metagraph shadows](https://github.com/eliottcassidy2000/math/commit/f2f11457b036a7df08503d53e544dbf24e95c0a2) suggested separating this necessary quotient restriction from a full decoding claim.
- [Binary reader thresholds](https://github.com/eliottcassidy2000/math/commit/a3ce068d2a408421a8cacdfc9f3e138515001eb9) suggested retaining an explicit worst-case miss budget on both margins, not a single average agreement count.

## Exact replay

Copy `component()` from [the linked sparse component replay](https://github.com/eliottcassidy2000/math/blob/a8c70d8026289d96c82ef29852d7835da08e96b3/research/mixed-plane-thirds-sparse-spectrum-and-critical-group.md), changing its final `return adj;` to `return [adj,queue.map(w=>[w.triple,mark(w)])];`. Append:
```js
const input=component();

const [adj,labels]=input,n=adj.length;
const side=Array(n).fill(-1),q=[0];side[0]=0;
for(const i of q)for(const j of adj[i])if(side[j]<0){side[j]=1-side[i];q.push(j);}else if(side[i]===side[j])throw Error("not bipartite");
const M=[...new Set(labels.map(x=>x[1]))].sort();
const cells=[0,1].map(s=>M.map(m=>q.filter(i=>side[i]===s&&labels[i][1]===m)));
if(M.length!==8||cells.some(C=>C.some(c=>c.length!==27)))throw Error("granules");
let bands=0;
for(let i=0;i<8;i++)for(let j=0;j<8;j++){
 const A=cells[0][i],B=cells[1][j],mat=A.map(x=>B.map(y=>+adj[x].includes(y)));
 if(labels[A[0]][0]===labels[B[0]][0]&&i!==j){
  if(mat.some(r=>r.some(Boolean)))throw Error("partner");continue;
 }
 const C=mat.map(r=>r.map(x=>1-x)), N=27;
 if(C.some(r=>r.reduce((s,x)=>s+x,0)!==6)||B.some((_,j)=>C.reduce((s,r)=>s+r[j],0)!==6))throw Error("degree");
 const K=C.map(r=>C.map(w=>r.reduce((s,x,i)=>s+x*w[i],0)));
 for(let a=0;a<N;a++)for(let b=0;b<N;b++){
  if(K[a].reduce((s,x,k)=>s+x*K[k][b],0)!==9*K[a][b]+36)throw Error("Gram");
 }
 bands++;
}
if(bands!==56)throw Error("block count");
function poss(t){
 const m=1728,k=m-2*t,low=k-21;
 function ok(x,q,s){
 if(x<s||q>27||q<1||s<1)return false;
 for(let y=q;y<=27;y++){
  const w=6*x*y-27*Math.min(x*(y-q),y*(x-s));
  if(w<=0||w*w<=9*x*(27-x)*y*(27-y))return true;
 }
 return false;
 }
 const out=[];
 for(let x=1;x<27;x++)for(let q=low;q<=21;q++)for(let s=low;s<=21;s++)
  if(ok(x,q,s)&&ok(27-x,k-q,k-s))out.push([x,q,s]);
 return out;
}
if(poss(851).length!==0||poss(852).length!==52)throw Error("integer test");
console.log(bands,poss(851).length,poss(852).length);

```
