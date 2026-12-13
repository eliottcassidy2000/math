# Two fixed unequal reads can be much cheaper than radix-seven packing

The [concept atlas's score–seam bridge](https://github.com/eliottcassidy2000/abstract-structures/blob/df480927131d32371cc34c5878adde69e04a3f91/abstract-concepts/marked-register-cross-topic-index.md) points to the [balanced-puncture result](https://github.com/eliottcassidy2000/math/blob/f8b55aac5d490c5c878268c61f8a87da3e34a5f3/research/rotating-tournament-pooled-puncture-blindspot-and-repair.md): the remaining unknown is an orientation of a known uniform-seam graph, in a known score fiber. The [adaptive continuation](https://github.com/eliottcassidy2000/math/blob/7efe89201cd202ae2438e973bef8fe5692dcd2fc/research/ramanujan_adaptive_pooled_puncture_six_seven_20261213.md) minimizes the number of reads in each fiber. The new cost here is actual vertices deleted across **two fixed** reads, each bank keeping at least one vertex. The two readings each return every bank's weighted outdegree after subtracting the known mixed and internal contributions.

**Exact result.** At six banks the least total deletion count is **6**, achievable with no bank deleting more than **2** vertices in either read. At seven banks it is **10** in total. The least possible per-bank cap at seven is **3**, and imposing that cap increases the least total to **11**. The lower bounds are for a pair fixed independently of the score fiber; they do not follow from, or contradict, the adaptive read counts.

## The missing mark is an unoriented zero pair

Encode each bank by the vector of counts assigned to it in the two reads. More generally allow h reads. In each coordinate put weights 1,2,4 on up to three distinct banks, and set those banks' weights in every other coordinate to zero. Leave two banks with vector zero. In every row the nonzero-coordinate bits identify every outgoing arrow toward a positive-weight bank; if a bank is itself weighted, its diagonal is just zero. Arrows from a zero bank to a weighted bank recovered this way also determine the reverse direction. The direction between the two zero banks follows from either of their original scores (or their known nonedge). Thus two zero vectors are not an ambiguity: antisymmetry and the old score repair precisely the one comparison left over.

This works on any known support, for up to **3h+2** banks, and costs at most 7 deletions per coordinate. For six banks use weights 1,2 on both axes (cost 6). For seven use 1,2,4 on one axis and 1,2 on the other (cost 10). This removes the superfluous nonzero weight that the earlier radix packing assigned to one of the pair.

To attain per-bank cap 3 at seven, one optimal two-read assignment has vectors
```
(0,0), (0,0), (0,1), (0,2), (1,0), (1,3), (3,0).
```
It costs 11 and works by the exact collision test below. In particular the tradeoff between total deletions and the largest deletion on any bank is real.

## Exact lower bounds from balanced antisymmetric differences

A collision is precisely a nonzero skew-symmetric matrix D, with entries in {-1,0,1}, annihilating the all-ones column and both weight columns. Necessity is subtraction of the two orientations. Conversely any such D is realized over a complete uniform-seam support: orient its nonzero pairs oppositely in two tournaments and give the zero pairs shared arbitrary orientations. It is enough to rule out complete-support collisions to obtain the upper witnesses on an arbitrary subgraph. Permuting the banks lets us enumerate multisets of weight vectors, including repeated zeros. A row can only have disjoint positive and negative neighbor sets with the same cardinality and the same vector sum. Backtracking through these admissible row pairs enforces antisymmetry exactly.

As a useful conceptual lower bound, a triple of equal weight vectors always leaves a triangle reversal ambiguous. Three pairs whose vector sums agree also collide: orient the six participating vertices as three pairs with all uniform arrows between pairs in a directed triangle, and reverse the arrows between the pairs. At each row the two neighboring pairs contribute their vector sums, so this last construction requires those **three pair sums to agree**. In the replay we use the full row criterion, not an assumption that distinct vectors or unequal pair sums suffice.

## Exact replay

```js
function collision(W){
 const k=W.length,all=(1<<k)-1;
 const sum=Array.from({length:all+1},()=>[0,0,0]);
 for(let s=1;s<=all;s++){const t=s&-s,j=31-Math.clz32(t),v=sum[s^t];sum[s]=[v[0]+1,v[1]+W[j][0],v[2]+W[j][1]];}
 const rows=W.map((_,i)=>{
  const R=[[0,0]],v=all^(1<<i);
  for(let s=v;s;s=(s-1)&v)for(let t=v^s;t;t=(t-1)&(v^s))
   if(sum[s].every((x,j)=>x===sum[t][j]))R.push([s,t]);
  return R;
 });
 const order=Array.from({length:k},(_,i)=>i).sort((i,j)=>rows[i].length-rows[j].length), chosen=[];
 function walk(i,hit){
  if(i===k)return hit?chosen.map(x=>x.slice()):null;
  const j=order[i];
  for(const [s,t] of rows[j]){
   let ok=true;for(let l=0;l<i;l++){const h=order[l];if((s>>h&1)!==(chosen[h][1]>>j&1)||(t>>h&1)!==(chosen[h][0]>>j&1)){ok=false;break;}}
   if(ok){chosen[j]=[s,t];const r=walk(i+1,hit||s!==0);if(r)return r;}
  }return null;
 }
 return walk(0,false);
}
function search(k,L,C=Infinity){
let b=Infinity,good=[],n=0;const V=Array.from({length:(L+1)**2},(_,i)=>[Math.floor(i/(L+1)),i%(L+1)]);
function gen(W,m,s){
 if(s>b||s>C)return;
 if(W.length===k){n++;if(!collision(W)){if(s<b){b=s;good=[];}good.push(W.slice());}return;}
 for(let j=m;j<V.length;j++){const z=V[j];gen([...W,z],j,s+z[0]+z[1]);}
}
gen([],0,0);return {b,good,n};
}
const a=search(6,6,6), b=search(7,6,10), c=search(7,2), d=search(7,3,11);
if(a.b!==6||a.good.length!==1||search(6,1).good.length||
   b.b!==10||b.good.length!==2||c.good.length||c.n!==6435||d.b!==11||d.good.length!==4)
 throw Error("minimum mismatch");
if(collision([[0,0],[0,0],[0,1],[0,2],[1,0],[1,3],[3,0]]))
 throw Error("cap-three witness");
```
