# Three ternary frieze planes: the 13-vertex extremal tournament is a single switching type

The [two-plane calculation](https://github.com/eliottcassidy2000/math/blob/2e4a20ca25917d5df166fd63d535426e6dbb3e64/research/tournament-simplex-frieze-mc3-paired-smith-returns.md) gives capacity seven over F3. For three planes we give a small reproducible census and identify the extremal tournament and its entire switching family. The number thirteen is the familiar small symplectic partial-ovoid capacity; this note gives a separate certificate, the marked triple refinement and the exact tournament count. For background see [Ceria and Pavese's partial-ovoid construction](https://doi.org/10.1002/jcd.21864).

Use the alternating pairing on F3^6 which is the sum of three determinant pairings. Since all nonzero scalars are ±1, pure signed tournament tables of rank ≤6 are exactly pairwise nonorthogonal projective point lists, choosing a sign representative at each vertex. Changes of those representatives are cut switches. Every alternating matrix of rank ≤6 has such a factor by ordinary alternating-pair elimination.

**Capacity and refinement.** There are two types of marked unordered nonorthogonal projective triples: dependent and independent. Normalize two points to the first symplectic pair by choosing representatives with pairing 1 and extending that pair to a symplectic basis. A third point is then (1,s,w) with s=±1 and w in the four-dimensional orthogonal complement. Swapping the two anchors symplectically replaces s by −s; the complement's symplectic group is transitive on its nonzero vectors, by extending any such vector to a symplectic basis. Thus use anchors (100000),(010000) and either (110000) or (111000). The common neighborhoods have 81 and 108 points. Exact clique search in them gives additional capacity **7 and 10** respectively. In particular a 13-point list contains no dependent triple. There are exactly **14,256** completions at the marked independent triple.

**All maximal 13-point lists form one projective symplectic orbit.** Count the incidence of an ordered triple in a 13-point set. There are 364 choices for the first point, 243 nonorthogonal choices for the second, and 160 independent choices for the third (162 common neighbors minus the two on their projective line). The count of sets is therefore
```
364·243·160·14256 / (13·12·11) = 117573120.
```
One 13-set is the cyclic list below, using indices 0,…,12:
```
100000 010000 222000 111220 221111 122122 121001
111120 212201 210020 220211 111222 221101
```
Its projective symplectic stabilizer has order 39. To certify this, choose any six independent marked representatives as a basis. Their images must be among the thirteen points; choose the sign on the first image once modulo the global central −I, and all remaining signs are forced by pairing with the first. Keep a tuple if the full 6×6 pairing agrees and the resulting linear map preserves the remaining points. This exact enumeration returns 39. The group order |PSp(6,3)|=3^9(3²−1)(3⁴−1)(3⁶−1)/2=4585351680 (choose a symplectic basis successively and divide by the scalar center). Its orbit size equals the entire incidence count.

**The regular representative and the labelled count.** The skew pairing array of the displayed cyclic list depends only on b−a mod 13 and is positive on steps {1,3,7,8,9,11}; all other nonzero steps have value −1. It is regular. If switching a proper nonempty subset takes one regular tournament of odd order to another, each vertex must have half of its cross-cut neighbors as out-neighbors, since switching reverses only the cross-cut edges. One shore has odd size and the other is nonempty, so this is impossible. Therefore the one projective orbit yields one relabelling-and-switching type and its regular representative is unique up to relabelling. The automorphism group has order 39: a permutation of the points induced by a symplectic projectivity preserves the regular tournament up to a switch, hence without any nontrivial switch. Conversely a permutation preserving the entire signed pairing extends linearly from a basis to a symplectic map and has the prescribed action on all remaining points by their pairings with the basis. Translation and multiplication by 3 modulo 13 exhibit all 39 permutations (the step set is invariant). Negation exchanges the two orientations. Thus the total number of labelled 13-tournaments of ternary rank at most six is
```
13!·2^12 / 39 = 653996851200.
```
Only one of these ingredients is a graphical dimension count: order 13 would not imply a canonical cyclic frame or uniqueness without the marked incidence and stabilizer calculations.

## Certificate

```js
const mod=x=>(x%3+3)%3;
const p=(x,y)=>mod(x[0]*y[1]-x[1]*y[0]+x[2]*y[3]-x[3]*y[2]+x[4]*y[5]-x[5]*y[4]);
const vec=s=>Array.from(s,Number);
const all=Array.from({length:729},(_,i)=>Array.from({length:6},(_,j)=>Math.floor(i/3**j)%3));
const projective=all.filter(v=>v.find(Boolean)===1);
const e=vec("100000"),f=vec("010000");
function count(g,target){
 const V=projective.filter(v=>p(e,v)&&p(f,v)&&p(g,v)),N=V.length;
 const bit=V.map((_,i)=>1n<<BigInt(i)),I=new Map(bit.map((b,i)=>[b,i]));
 const A=V.map(v=>V.reduce((z,w,i)=>p(v,w)?z|bit[i]:z,0n));let total=0;
 function go(P,k){
  let U=P,layer=0,W=[],col=[];
  while(U){layer++;let Q=U;while(Q){
   const b=Q&-Q,i=I.get(b);W.push(i);col.push(layer);
   U^=b;Q&=~(A[i]|b);
  }}
  // Each layer is independent. Its index is an upper bound
  // on the clique size in the remaining prefix.
  for(let j=W.length-1;j>=0;j--){
   if(k+col[j]<target)return;
   const i=W[j];if(k+1===target)total++;else go(P&A[i],k+1);
   P^=bit[i];
  }
 }
 go((1n<<BigInt(N))-1n,0);return [N,total];
}
if(count(vec("110000"),8).join()!=="81,0"||
   count(vec("110000"),7)[1]===0||
   count(vec("111000"),11).join()!=="108,0"||
   count(vec("111000"),10).join()!=="108,14256")throw Error("marked clique census");
const V="100000 010000 222000 111220 221111 122122 121001 111120 212201 210020 220211 111222 221101".split(" ").map(vec);
const F=new Set([1,3,7,8,9,11]);
for(let i=0;i<13;i++)for(let j=0;j<13;j++)
 if(p(V[i],V[j])!==(i===j?0:F.has((j-i+13)%13)?1:2))throw Error("circulant");
function lin(A,t){return Array.from({length:6},(_,j)=>mod(A.reduce((v,w,i)=>v+t[i]*w[j],0)));}
const key=x=>x.join(""),norm=x=>key(x.map(z=>mod(z*x.find(Boolean))));
let B=[];
for(const v of V){
 const span=new Set(all.slice(0,3**B.length).map(t=>key(lin(B,t))));
 if(!span.has(key(v)))B.push(v);
}
const coords=new Map(all.map(t=>[key(lin(B,t)),t]));
if(B.length!==6||coords.size!==729)throw Error("basis");
const S=new Set(V.map(norm));let stabilizers=0;
function stab(A,U){
 if(A.length===6){
  if(V.every(v=>S.has(norm(lin(A,coords.get(key(v)))))))stabilizers++;
  return;
 }
 for(let i=0;i<13;i++)if(!(U>>i&1)){
  let w=V[i];
  if(A.length){
   const s=mod(p(B[0],B[A.length])*p(A[0],w));w=w.map(x=>mod(x*s));
  }
  if(A.every((v,j)=>p(v,w)===p(B[j],B[A.length])))stab([...A,w],U|(1<<i));
 }
}
stab([],0);
if(stabilizers!==39)throw Error("stabilizer "+stabilizers);
```

No equality of real planar sign charts, ternary determinant planes, positive frieze realizations or the Mondrian physical seam model is implied.
