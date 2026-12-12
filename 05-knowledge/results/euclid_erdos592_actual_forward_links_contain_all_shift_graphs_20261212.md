# Every finite shift graph occurs inside one actual Darby forward link

On the published [Darby Γ₁ graph](https://doi.org/10.1006/jctb.1999.1903) on G_(ω³), the forward-link chromatic numbers are **unbounded**. For every s, one can put an induced copy of the ordinary shift graph on pairs (i,j), 1≤i<j≤s, inside the forward link of a single vertex A. Thus the proposal to split Darby's graph by using a uniformly bounded proper coloring of each forward link cannot work on this witness. This is not an obstruction to every finite edge palette or either answer to [#592](https://www.erdosproblems.com/592).

## The shared four-gap host

Use the [forward gap projection](https://github.com/eliottcassidy2000/math/commit/c40356573cfd7a5a58d843e6a64e5dc55958972e). Its necessary condition for adjacency is central containment and at least one endpoint touch. We realize the four-gap tuples
```
B_(i,j) in A gaps (i, j, 4s−2j, 4s−2j+1).
```
Choose the fixed outer word A with an initial and final box, an interior countdown containing only one triangle mark (at marked position s+1), and ordinary labels at every other indicated position. Its gaps are indexed after these indicated labels, with the left/end padding swept into the exterior A runs. In particular for every pair (i,j), A's two flanks have no triangle, its middle contains the triangle, and its three internal runs have no box.

For each left gap t=1,…,s, distinguish incoming vertices B_(i,t) with i<t, which use this as their second A-gap, and outgoing vertices B_(t,k) with t<k, which use it as their first A-gap. Inside gap t perform the following batches, with each line performed for every vertex of the specified family:
1. Incoming vertices: an exterior box batch, including preparation for an exact three-letter ordinary–triangle–ordinary itinerary.
2. Outgoing vertices: a first box batch.
3. Incoming vertices: the first ordinary letter.
4. Outgoing vertices: a second box batch.
5. Incoming vertices: the triangle letter.
6. Outgoing vertices: a third box batch.
7. Incoming vertices: the last ordinary letter, then pause.

At the two far-right gaps of B_(i,j), finish its active block with a box in the first gap, and finish all remaining top blocks in the second gap, again with a box. All coordinate labels used in the different words are distinct.

For A versus B_(i,j), the three outgoing batches merge into the first B run, and the exterior box before its internal itinerary marks its second B run. The two far-right gaps supply the last two boxed runs, so A→B_(i,j) is an actual Γ-edge.

For B=B_(i,j) and C=B_(j,k), project gap j onto those two words. It gives B's exterior boxed prefix, then C box / B ordinary / C box / B triangle / C box / B ordinary. C's remaining three A-gaps are all before B's first far-right gap, since 4s−2k+1<4s−2j, so they merge into C's fourth boxed run. B's two concluding boxes give its terminal exterior run. This is exactly B→C in Darby's definition. Conversely any edge in the same forward link must obey the touching rule, and a right touch is impossible because all third gaps are even and all fourth gaps are odd. The only possible left touch is j=i′ for pairs (i,j),(i′,j′). Thus no unwanted edges are present.

## Why the schedules are actual ordinal vertices

Use the [verified ordinal countdown controller](https://github.com/eliottcassidy2000/math/commit/cb7ad4bf7ffc8e8e7a044a51265447bc3c187b0a), not an assumption that marked abstract words are automatically valid. A starts with a top selector opening at least two ω² blocks. Its initial exterior batch finishes the first and prepares the chosen ordinary–triangle–ordinary itinerary in the second, with as many ordinary labels on each side as specified above. It finishes after all gap batches.

Each B_(i,j), in its first A-gap, opens a top selector large enough to leave at least six ω² blocks. It can finish one whole block in each of its three prescribed outgoing box batches, pausing without changing residual rank. In its second A-gap it finishes another whole block, then uses the countdown controller inside the next block to prepare exactly one ordinary label, one triangle, and one ordinary label, pausing at a positive finite remainder. This is the incoming itinerary. The third A-gap completes that active ω² block; the fourth completes all the unused ones. Each box batch is uninterrupted as a word for the pairwise projection it belongs to, and no required ordinary or triangle letter is replaced by a batch.

At every selector use an integer larger than all labels emitted so far and larger than the finite countdown reserve needed at that selector. Before a prescribed interior itinerary, expend the surplus in its allowed exterior box batch. All these countdowns cost finite numbers of labels and do not constrain the pauses in other vertices. Thus the same single globally increasing label schedule realizes all pairs (`i,j`) simultaneously. The proof does not bound the numeric sizes of the padded labels.

The shift graph has chromatic number ceil(log₂ s). For the lower bound the sets of colors used on outgoing pairs at i and j must differ whenever i<j, since the color of (i,j) occurs in the first and cannot occur in the second. The highest differing binary digit gives the matching upper bound. This proves actual unbounded forward-link chromatic number, not just unboundedness in a simplified necessary-condition graph.

## Compact schedule replay

This checks the marked pair projections before replacing each box placeholder by its legal countdown batch. The countdown justification is the symbolic construction above. Across s=3,…,25 it checks 242,190 pairs of inner vertices, plus all outer-neighbor tests.

```js
function build(s){
const rows=new Map, all=[];
function emit(k,m){if(!rows.has(k))rows.set(k,[]);rows.get(k).push([all.length,m]);all.push(k);}
const id=(i,j)=>i+":"+j;
for(let g=0;g<=4*s+2;g++){
 emit("A",g===0||g===4*s+2?"B":g===s+1?"T":"u");
 if(g<=s&&g>0){
  const I=Array.from({length:g-1},(_,i)=>id(i+1,g)),O=Array.from({length:s-g},(_,i)=>id(g,g+i+1));
  for(const b of I)emit(b,"B");
  for(const mark of ["u","T","u"]){
   for(const c of O)emit(c,"B");
   for(const b of I)emit(b,mark);
  }
 }
 for(let i=1;i<=s;i++)for(let j=i+1;j<=s;j++)if(g===4*s-2*j||g===4*s-2*j+1)emit(id(i,j),"B");
}
return rows;
}
function gamma(a,b){
 let i=0,j=0,L=[];
 while(i<a.length||j<b.length){
  const k=i<a.length&&(j===b.length||a[i][0]<b[j][0])?0:1, mark=k===0?a[i++][1]:b[j++][1];
  if(!L.length||L.at(-1)[0]!==k)L.push([k,""]);
  L.at(-1)[1]+=mark;
 }
 if(L.length!==9||L[0][0]!==0)return false;
 const [[,a0],[,b0],[,a1],[,b1],[,a2],[,b2],[,a3],[,b3],[,a4]]=L;
 return [a0,a4,b0,b1,b2,b3].every(w=>w.includes("B"))&&
      [a1,a3].every(w=>/^u+$/.test(w))&&a2.includes("T")&&!a2.includes("B");
}
let cnt=0;
for(let s=3;s<=25;s++){
 const rows=build(s), A=rows.get("A"), pairs=[];
 for(let i=1;i<=s;i++)for(let j=i+1;j<=s;j++){
  const k=i+":"+j, x=rows.get(k);
  if(!gamma(A,x))throw Error([s,k,"root"]);
  for(const [a,b,p] of pairs){
   if(gamma(p,x)!==(b===i)||gamma(x,p))throw Error([s,i,j,a,b,"shift"]);
   cnt++;
  }
  pairs.push([i,j,x]);
 }
}
if(cnt!==242190)throw Error('comparison count');
console.log(cnt);
```
