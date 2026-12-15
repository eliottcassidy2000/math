# Exactly 27 right-shore sums restore the 288-read optimum

Start with the [192 independent ternary digits of the named pencil](https://github.com/eliottcassidy2000/absolute-shtuka/commit/669d99277cb9a807860dcfa8abfe08de6075f9f0). Each sum must involve different meetings on one common named graph line. Fermat's [left-only optimum of 327](https://github.com/eliottcassidy2000/absolute-shtuka/blob/74628154ed6c8e740f4cd3c56b2ff08f75b03b21/sources/fermat-project11-ternary-pencil-one-shore-sums-only-327.md) leaves a clear question: among banks with the globally optimal 288 queries, how many sums *must* use the right shore? The answer is **27**. A bank with 261 left and 27 right sums attains it and corrects one wrong reply.

## Lower bound

The read multigraph of an optimal bank is cubic: each of 192 coordinates must appear in at least three sums to correct one error, and 288 sums give exactly 576 appearances. Each left line holds an even number (6 or 8) of digits. Its cut in the cubic graph therefore has even size, since its cut size is three times its number of digits minus twice its internal edge count. It cannot have cut size zero: that would make its isolated local code a nine- or twelve-read left-only bank, below the exact Fermat bounds of eleven or thirteen. So every one of 27 left blocks needs at least two external incidences. One right-shore sum pays for two, giving 27. A right-shore sum between distinct meetings always joins distinct left blocks because the named meeting graph is simple.

## Construction

Take the explicit cyclic order of the 27 left blocks in the replay. Every consecutive pair shares the displayed right graph, and the incoming and outgoing right labels at each left block are distinct. In each block, put its two incident meetings first and use the appropriate 3-edge-connected cubic graph in the replay. The vertices are its digits, with successive pairs from the same meeting. Delete edge 02, assign vertex 0 to the incoming port and vertex 2 to the outgoing port, and connect successive blocks by those ports. Both small local graphs use only edges across different meetings, and both retain a triangle after edge 02 is deleted.

Deleting any two query rows leaves each connected component nonbipartite. If both deletions are between blocks, every surviving component contains an intact block and its triangle. If one is internal and one is external, every block stays internally connected (count the initial port-edge deletion and the new internal deletion against 3-edge-connectivity); the outer cycle becomes a path. If both are internal in different blocks, every block is connected. If both are internal in the same block, adding the port edge would reconnect that block by 3-edge-connectivity, and the rest of the intact outer cycle provides a replacement path between the ports. In all cases with an internal deletion at least one intact triangle lies in the connected graph. Over F3 a zero on a sum forces opposite values at its endpoints, so a connected component with an odd cycle has trivial kernel. Therefore erasing any two rows leaves an injective code, exactly what distance at least three requires.

The outer cycle is a smaller coupling than [truncating the whole meeting graph](https://github.com/eliottcassidy2000/math/blob/21dd96648d78e2d2e9a63cea0b2dda93d99fadc0/research/ramanujan_project11_ternary_same_graph_pair_bank_288.md). The lower bound shows why making a few right-shore exceptions cannot recover the entire gap: every left block needs to participate. No simultaneous Witt lift or source-pivot identification is claimed.

## Replay (all 41,328 paired deletions)

```js
function verify() {

const E=[[0,31],[0,30],[0,53],[0,35],[1,37],[1,47],[1,46],[1,34],[2,28],[2,49],[2,43],[3,33],[3,28],[3,53],[3,34],[4,30],[4,33],[4,35],[4,50],[5,37],[5,35],[5,48],[6,37],[6,32],[6,53],[6,40],[7,50],[7,28],[7,45],[7,33],[8,42],[8,36],[8,44],[8,34],[9,35],[9,47],[9,40],[9,43],[10,42],[10,36],[10,39],[11,50],[11,46],[11,51],[12,51],[12,40],[12,27],[12,45],[13,49],[13,39],[13,32],[14,39],[14,51],[14,27],[15,45],[15,31],[15,44],[16,32],[16,49],[16,38],[16,29],[17,40],[17,44],[17,48],[17,31],[18,27],[18,46],[18,38],[19,41],[19,45],[19,29],[19,43],[20,47],[20,48],[20,52],[21,42],[21,36],[21,39],[22,41],[22,29],[22,51],[22,32],[23,44],[23,33],[23,52],[24,29],[24,38],[24,31],[24,30],[25,41],[25,30],[25,49],[26,38],[26,27],[26,50],[26,52]], order=[0,5,20,1,11,4,3,2,25,19,9,6,13,10,21,8,23,7,15,17,12,14,22,16,18,26,24], colors=[35,48,47,46,50,33,28,49,41,43,40,32,39,42,36,44,33,45,31,40,27,51,29,38,27,38,31], local=[[[0,2],[0,3],[0,4],[1,2],[1,4],[1,5],[2,5],[3,4],[3,5]],[[0,2],[0,3],[0,4],[1,2],[1,4],[1,6],[2,6],[3,5],[3,7],[4,7],[5,6],[5,7]]];
if(new Set(order).size!==27||colors.some((v,j)=>v===colors[(j+26)%27]))throw Error('order');
const read=[], pins=[];
for(let j=0;j<27;j++){
 const u=order[j],L=E.flatMap(([a,b],i)=>a===u?[i]:[]), prev=colors[(j+26)%27], next=colors[j];
 const l=L.find(i=>E[i][1]===prev),r=L.find(i=>E[i][1]===next);if(l===undefined||r===undefined||l===r)throw Error([u,prev,next]);
 const slots=[l,r,...L.filter(v=>v!==l&&v!==r)].flatMap(i=>[2*i,2*i+1]);pins.push([slots[0],slots[2]]);
 for(let [a,b] of local[L.length-3])if(a!==0||b!==2)read.push([slots[a],slots[b]]);
}
const left=read.length;
for(let j=0;j<27;j++)read.push([pins[j][1],pins[(j+1)%27][0]]);
if(left!==261||read.length!==288)throw Error('sizes');
for(let j=0;j<288;j++){const [a,b]=read[j],u=E[a>>1],v=E[b>>1];if((a>>1)===(b>>1)||u[j<left?0:1]!==v[j<left?0:1])throw Error('locality');}
const A=Array.from({length:192},()=>[]);
read.forEach(([a,b],i)=>{A[a].push([b,i]);A[b].push([a,i]);});
if(A.some(a=>a.length!==3))throw Error('degrees');
for(let i=0;i<288;i++)for(let j=i+1;j<288;j++){
 const c=new Int8Array(192);for(let v=0;v<192;v++)if(!c[v]){
  const q=[v];let odd=false;c[v]=1;
  for(let k=0;k<q.length;k++)for(let [w,h] of A[q[k]])if(h!==i&&h!==j){
   if(!c[w]){c[w]=-c[q[k]];q.push(w);}
   else if(c[w]===c[q[k]])odd=true;
  }
  if(!odd)throw Error([i,j,v]);
 }}
return {reads:read.length,left,right:read.length-left,checked:288*287/2};

}
console.log(verify());
```
