# The 448 regular primitive-blind nine-tournaments collapse to six isomorphism classes

The [448-mask binary census](https://github.com/eliottcassidy2000/math/commit/8d9116660ea905593add043884299e48c17d508d) gave 80 orbits under named translations and converse. The full S9 isomorphism quotient is much smaller: exactly SIX classes, all self-converse. This is a constrained A000568 count, where the blindness constraint is a chart property (not every labeling of an underlying class necessarily satisfies it).

Encode the orientation chart x_(v,d) by bit index 4v+d−1. The following representatives, member counts *within the 448-mask bank*, automorphism group orders, and number of converse isomorphisms are exact:

| decimal mask | members | Aut order | anti-isomorphisms |
|---:|---:|---:|---:|
|0|36|9|9|
|17184064512|108|3|3|
|553783329|36|9|9|
|17737847841|108|3|3|
|6460805505|52|81|81|
|23644870017|108|3|3|

The 81-order class is consistent with the 3×3 wreath-product symmetry, while the three order-three classes are distinct even under all relabelings. All six representatives are pairwise nonisomorphic. Thus the restricted quotient has no pairwise-converse nonself class; every one of its six nodes is self-converse. Do not conflate this with the full n=9 A000568 universe.

## Exact finite replay

Generate all period-three regular boards from a_i−b_(i+1)=c, c∈{−1,0,1,2}, and free distance-three bits. Compare with the proposed representatives by enumerating compatible partial relabelings: each new mapping must preserve every already mapped arc. This pruning is exact, and the same recursion counts automorphisms and anti-isomorphisms when no early stop is requested.

```js
let reps=["0","17184064512","553783329","17737847841","6460805505","23644870017"].map(BigInt);
function adj(bits){
 let A=Array.from({length:9},()=>Array(9).fill(0));
 for(let v=0;v<9;v++)for(let d=1;d<=4;d++){
  let u=(v+d)%9,b=Number(bits>>BigInt(v*4+d-1)&1n);
  A[v][u]=b;A[u][v]=1-b;
 }return A
}
function iso(A,B,first=false){
 let p=[],used=0,count=0;
 function rec(v){
  if(v===9){count++;return first}
  for(let u=0;u<9;u++)
   if(!(used>>u&1)&&p.every((w,i)=>A[v][i]===B[u][w])){
    p.push(u);used|=1<<u;
    if(rec(v+1)&&first)return true;
    used^=1<<u;p.pop()
   }
  return false
 }
 rec(0);return count
}
let R=reps.map(adj),count=R.map(()=>0),S=new Set();
for(let c=-1;c<=2;c++)for(let b=0;b<8;b++)for(let h=0;h<8;h++){
 let opts=[];
 for(let i=0;i<3;i++){
  let a=c+(b>>((i+1)%3)&1),l=[];
  for(let s=0;s<4;s++)if((s&1)+(s>>1)===a)
   l.push((s&1)|((b>>i&1)<<1)|((h>>i&1)<<2)|((s>>1)<<3));
  opts.push(l)
 }
 for(let x of opts[0])for(let y of opts[1])for(let z of opts[2]){
  let code=0n,rr=[x,y,z];
  for(let v=0;v<9;v++)code|=BigInt(rr[v%3])<<BigInt(4*v);
  S.add(String(code));
  let hit=R.map((a,i)=>iso(adj(code),a,true)?i:-1).filter(i=>i>=0);
  if(hit.length!==1)throw Error("class mismatch");count[hit[0]]++
 }
}
let aut=R.map(a=>iso(a,a)),anti=R.map(a=>iso(a,a.map((r,i)=>r.map((x,j)=>i===j?0:1-x))));
if(S.size!==448||String(count)!=="36,108,36,108,52,108"||
 String(aut)!=="9,3,9,3,81,3"||String(anti)!==String(aut))throw Error("replay");
for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++)
 if(iso(R[i],R[j],true))throw Error("duplicate class");
```

Direct execution checks all 448 boards and all six automorphism and converse counts. The full S9 quotient is exact because the permutation backtracking is exhaustive, not because a hash or color invariant was assumed complete. The six representatives can each be independently checked from their decimal bit encodings.

Roots: A000568 parity/self-converse structure, nine-clock partner persistence, and 81=3⁴ automorphism count reminiscent of ternary-tree recursive symmetry. This complements the peer four-type carpet rational canonical law with a different, actual isomorphism enumeration on a constrained chart.
