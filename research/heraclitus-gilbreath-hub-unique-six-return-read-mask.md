# The ten-return two-type obstruction has a unique six-return read mask

[Hadamard's five-prime bank](https://github.com/eliottcassidy2000/math/blob/6fb3cd89cb67e75cf60018dd8ec7d4e03bf4ecd7/research/gilbreath-ten-return-two-type-obstruction-phase-triangles-and-pentagon.md) has three viable triangle charts and one pentagon chart. The minimum number of return positions to **mark before knowing the coherent phase choice** is not five. It is six, and the unique inclusion-minimal mask is **{1,2,4,5,6,7}**, in one-based positions. Thus all 16 obstructing masks are exactly its supersets.

The initial phase candidates are fixed to the individually ten-permissive phase lists for the five primes. At marked positions require every prime's read to allow the chosen physical word, with at most two word IDs on the mask; do not test the unmarked positions for shared compatibility. In particular one may not throw away eight of the twelve phase charts merely because they have empty digits somewhere on the full tape. The six-mask independently detects those empties: all eight have a zero at return 6 block 5 or return 7 block 5. For the remaining four charts the original three triangles and pentagon are entirely inside the mask. This proves sufficiency.

To prove each mark is compulsory, delete it and give one coherent phase tuple and a two-type tape on the remaining five marks. Phase order is (293,389,337,419,331); IDs follow the pinned five-block ordering.

| Omitted mark | Coherent phase tuple | Word IDs at the other marks, in increasing order |
|---:|:---|:---|
|1|199,151,105,382,111|75,32,75,75,32|
|2|199,151,105,382,111|17,102,17,102,17|
|4|199,151,105,382,111|17,72,17,72,17|
|5|199,151,105,382,108|14,78,78,78,14|
|6|199,151,105,382,111|3,3,32,3,32|
|7|199,151,105,382,108|5,78,78,5,78|

Any subset of all ten returns missing one of these compulsory marks might also include marks 3, 8, 9 or 10, so the table by itself would not establish global necessity. The exact replay below also checks the full nine-position complement of each mark directly, and scans all 1,024 masks. For each phase chart, a two-type fill exists exactly when a bipartition of the marks has a nonempty digit intersection for each color and coordinate. This exact test does not assume pairwise intersection is sufficient. It distinguishes chart-wise witness size from the size of one read mask working over the whole phase family.

## Replay

Start with the pinned [five-block construction](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). Use Hadamard's phase compiler, reproduced here, followed by the new mask test.

```js
const primes=[293,389,337,419,331],V=blocks.filter(b=>b.length>1);
const F=V.map(v=>(1<<v.length)-1);
function phaseBoxes(p){
 const A=Array.from({length:p},(_,r)=>{
  const D=blocks.map(b=>b.reduce((s,a,k)=>a.every(o=>(r+o)%p)?s|(1<<k):s,0));
  return D.every(Boolean)?D.filter((_,i)=>blocks[i].length>1):null;
 });
 return A.flatMap((_,r)=>{
  const B=Array.from({length:10},(_,j)=>A[(r+60060*j)%p]);
  return B.every(Boolean)?[[r,B.flat()]]:[];
 });
}
const C=primes.map(phaseBoxes);
if(JSON.stringify(C.map(B=>B.map(x=>x[0])))!=="[[199,204],[151,195],[105],[382],[108,111,290]]")throw Error("wrong phases");

const charts=[];
function get(j,mask){if(j===C.length){charts.push(mask);return;}
 for(const [r,D] of C[j])get(j+1,mask.map((x,k)=>x&D[k]));
}
get(0,Array.from({length:50},(_,i)=>F[i%5]));
function ok(mask,M){
 const L=[];for(let i=0;i<10;i++)if(mask>>i&1)L.push(i);
 for(let q=0;q<1<<Math.max(0,L.length-1);q++){
  const A=F.slice(),B=F.slice();
  for(let j=0;j<L.length;j++){const D=q>>j&1?B:A;
   for(let k=0;k<5;k++)D[k]&=M[5*L[j]+k];}
  if(A.every(Boolean)&&B.every(Boolean))return true;
 }
 return false;
}
const S=[1,2,4,5,6,7].reduce((m,i)=>m|1<<(i-1),0);
for(let m=0;m<1024;m++)if(charts.every(M=>!ok(m,M))!==((m&S)===S))
 throw Error("read-mask classification");
```

This concerns an exact wheel readout under a named bank and fixed candidate phase lists. It is not a proof about consecutive primes or Gilbreath's prime-2 boundary.
