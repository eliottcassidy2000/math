# The 31-label residual bank can realize pair parity but needs seven cyclic orbits

Use the complement of the [named 23-sheet packing](https://github.com/eliottcassidy2000/math/blob/687540546b37f2d184902305c7872e44e8df5243/research/tournament-31-steiner-distance-930-two-bank-replay.js), after all 23 omissions. It contains 930 triangles in 30 translation orbits. The [maximum cyclic packing theorem](https://github.com/eliottcassidy2000/math/blob/5a94e21c4e4f576eae1182dc732c6f45ef2143be/research/tournament-31-cyclic-steiner-maximum-23.md) excludes one more cyclic sheet, so it cannot realize every pair exactly once by complete orbits. If we only ask for each pair to be used an odd number of times, it *can* do so cyclically, with exactly seven orbits minimum (217 triangles).

An explicit choice is obtained by translating all seven starters:

    {0,1,28}, {0,2,17}, {0,2,20}, {0,2,25},
    {0,3,22}, {0,3,24}, {0,5,18}.

For each of the 15 undirected distances, the pair multiplicity across a full orbit is its multiplicity among the three edges of the starter. In this example every distance occurs once except 2, 9 and 11, which occur three times. Working modulo two, each orbit contributes the XOR of its three distance bits, with repetitions canceling. The minimum-size exact subset is therefore given by the following finite 15-bit DP. This also independently verifies that the sparse cyclic analogue of the parity equation passes, even though the exact-one equation fails.

```js
const pack=[[[0,1,3],[0,4,12],[0,5,14],[0,6,16],[0,7,18]],[[0,1,5],[0,2,10],[0,3,14],[0,6,18],[0,7,16]],[[0,1,7],[0,2,11],[0,3,15],[0,4,14],[0,5,13]],[[0,1,9],[0,2,5],[0,4,15],[0,6,19],[0,7,17]],[[0,1,11],[0,2,7],[0,3,19],[0,4,13],[0,6,14]],[[0,1,12],[0,2,6],[0,3,13],[0,5,22],[0,7,15]],[[0,1,13],[0,2,22],[0,3,7],[0,5,15],[0,6,23]],[[0,1,14],[0,2,23],[0,3,9],[0,4,20],[0,5,12]],[[0,1,15],[0,2,9],[0,3,21],[0,4,23],[0,5,11]],[[0,1,17],[0,2,27],[0,3,8],[0,7,20],[0,9,19]],[[0,1,21],[0,2,14],[0,3,27],[0,5,23],[0,6,15]],[[0,1,23],[0,2,15],[0,3,20],[0,4,10],[0,5,24]],[[0,1,25],[0,2,19],[0,3,11],[0,4,22],[0,5,21]],[[0,1,27],[0,2,18],[0,3,25],[0,7,21],[0,8,19]],[[0,1,29],[0,4,17],[0,5,25],[0,7,23],[0,9,21]],[[0,1,18],[0,2,28],[0,4,25],[0,7,22],[0,8,20]],[[0,1,19],[0,2,26],[0,3,23],[0,4,21],[0,6,22]],[[0,1,20],[0,2,24],[0,3,26],[0,4,18],[0,6,21]],[[0,1,4],[0,2,12],[0,5,16],[0,6,13],[0,8,17]],[[0,1,6],[0,2,13],[0,3,10],[0,4,16],[0,8,22]],[[0,1,8],[0,2,21],[0,3,16],[0,4,9],[0,6,17]],[[0,1,10],[0,2,8],[0,3,18],[0,4,11],[0,5,17]],[[0,1,26],[0,2,16],[0,3,12],[0,4,24],[0,8,18]]];
function setup(pack){
const n=31,K=(a,b,c)=>[a,b,c].sort((x,y)=>x-y).reduce((z,x)=>z*n+x,0),gone=new Set();
for(const sheet of pack)for(const t of sheet)for(let a=0;a<n;a++)gone.add(K(...t.map(x=>(x+a)%n)));
const E=[],ei=Array.from({length:n},()=>[]),T=[],lists=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ei[i][j]=E.length;E.push([i,j]);lists.push([]);}
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(!gone.has(K(i,j,k))){
const v=[ei[i][j],ei[i][k],ei[j][k]];for(const e of v)lists[e].push(T.length);T.push([i,j,k,v]);}
return {E,T,lists};}
const {T}=setup(pack);
const dist=x=>Math.min(x,31-x), M=new Map();
for(const [a,b,c] of T){
 const canon=Math.min(...[a,b,c].map(y=>{
  const X=[a,b,c].map(x=>(x-y+31)%31).sort((u,v)=>u-v);
  return 31*X[1]+X[2];
 }));
 M.set(canon,[b-a,c-a,c-b].reduce((s,x)=>s^(1<<(dist(x)-1)),0));
}
if(M.size!==30)throw Error("wrong residual size");
let best=new Uint8Array(32768).fill(255); best[0]=0;
for(const m of M.values()){
 const next=best.slice();
 for(let x=0;x<32768;x++)if(best[x]+1<next[x^m])next[x^m]=best[x]+1;
 best=next;
}
if(best[32767]!==7)throw Error("wrong parity optimum");
let t=0;
for(const [x,y] of [[1,28],[2,17],[2,20],[2,25],[3,22],[3,24],[5,18]]){
 let s=M.get(31*x+y);
 if(s===undefined)throw Error("missing orbit");
 t^=s;
}
if(t!==32767)throw Error("bad witness");
```

This is an exact result for the named cyclic complement. It does not settle whether a noncyclic sheet fits there, whether a distance-five bank exists, or whether parity solutions with fewer physical triangles exist without requiring whole orbits.
