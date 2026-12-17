# The Rule 90 carousel port has different fault radii at odd and even orders

The [intrinsic successor decoder](https://github.com/eliottcassidy2000/math/blob/1c802cebdc2bfbb1261a7bb0e7865dfa7b9eba7a/research/rule90-intrinsic-adjacent-port-carousel-tournament.md) uses the cyclic-triangle count of an arc. Here we measure resilience against a reversed arrow on a fixed set of vertex labels. This extends the [first-42 atlas](https://github.com/eliottcassidy2000/numerology/blob/01e46c5b7d8efa5e85f105d4345c6f1f7da99725/atlases/first-42-erdos-structural-index.md) at the odd/even boundary.

**Odd orders n≥5:** the minimum distance between distinct labelled carousel orientations is three arrows. Its distance-three neighbors are *exactly* the n adjacent transpositions of its circular order. A single reversed arrow is always correctable.

**Even orders n≥4:** use the canonical one-vertex puncture of the next odd carousel. Each labelled punctured orientation has exactly three other valid punctured orientations at distance one. Two retain the same directed survivor cycle and one changes it by swapping two neighboring survivors. Thus even the Rule 90 successor port is not in general correctable from a single wrong arrow. This is a statement about all choices of seed: the port changes at some seeds, not necessarily at an arbitrary specified one.

## Odd proof

Let N=2m+1 and orient each edge forwards by at most m steps. A single bad arrow shifts the two outdegrees to m−1 and m+1, pinning the error's endpoints and therefore the correction. More generally the flipped arrows between two regular tournaments must be balanced at every vertex (on those arrows, indegree equals outdegree in the original orientation). A nonempty difference thus contains at least three edges, and at weight three it is the reversal of a directed triangle.

In the original circle write a,b,c for the three successive gaps of that directed triangle, all in [1,m], so a+b+c=2m+1. Place its first vertex at 0. After the flip its out-neighborhood consists of the forward chain 1,…,m with the point a removed, together with the original predecessor at −c. This added point beats the prefix w≤m−c and loses to the suffix w≥m−c+1. If both parts still have a vertex, they form a directed triangle with −c. An out-neighborhood of any carousel is transitive. Hence either c=m, or c=m−1 and a=1, or c=1 and a=m. The middle case would make b=m+1, a contradiction. Apply the same condition at the other two vertices. The only possible gap multiset is {1,m,m}.

Conversely exchanging the two adjacent labels at x and x+1 changes the arrow between them and their two arrows to x+m+1, because no other vertex distinguishes their orientation to it. These are exactly the directed triangles with gap multiset {1,m,m}. Each has one short edge so there are exactly N such moves and they are distinct. The distance-three graph on labelled odd carousels is therefore the cyclic adjacent-swap graph, not an arbitrary triangle-flip graph.

## Puncture proof

Call the missing vertex *. On the survivors the two outdegrees are m and m−1. The unique regular completion attaches * by having it beat the high-degree vertices and lose to the low-degree vertices. If a one-arrow flip stays in the punctured-carousels family, it must go from high→low to low→high, swapping the degree types of its endpoints. The two completions then differ in the flipped edge and the two incident edges of *, a distance-three triangle. Conversely every odd distance-three triangle through * projects to a single valid even arrow change.

Exactly three adjacent swaps produce such a triangle: the two incident swaps at * and the one adjacent pair whose common opposite is *. The former two leave the survivor order unchanged, after deleting * and ignoring where the cycle starts. The third changes the directed survivor cycle. For four survivors it also changes the undirected adjacency graph (swapping adjacent labels does not preserve that graph); the same holds at every larger even order. Thus it changes the labeled Rule 90 operator, not merely the direction convention.

## Check

The following check reconstructs each putative orientation from its one-triangle arcs. For the even case it compares survivor cycles based at the same surviving vertex, so a moved puncture is not counted as a port change.

```js
const run=()=>{
function verify(N){
 const m=(N-1)/2;
 const C=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>+(0<(j-i+N)%N&&(j-i+N)%N<=m)));
 const rev=(T,i,j)=>{T[i][j]^=1;T[j][i]^=1;};
 function cycle(T){
  const n=T.length,S=[];
  for(let i=0;i<n;i++) {const I=[];
   for(let j=0;j<n;j++)if(T[i][j]){
    let d=0;for(let k=0;k<n;k++)d+=T[j][k]&T[k][i];
    if(d===1)I.push(j);
   }
   if(I.length!==1)return null;S.push(I[0]);
  }
  let q=0,L=[];do{L.push(q);q=S[q];if(L.length>n)return null;}while(q!==0);
  if(L.length!==n)return null;
  for(let i=0;i<n;i++)for(let d=1;d<n;d++)if(T[L[i]][L[(i+d)%n]]!==+(d<=(n-1)/2))return null;
  return L;
 }
 let count=0;
 for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++){
  const k=C[a][b]+C[b][c]+C[c][a];if(k!==0&&k!==3)continue;
  rev(C,a,b);rev(C,b,c);rev(C,c,a);
  count+=Boolean(cycle(C));rev(C,a,b);rev(C,b,c);rev(C,c,a);
 }
 const E=C.slice(1).map(x=>x.slice(1));
 function full(E){
  const d=E.map(x=>x.reduce((a,b)=>a+b));
  if(d.some(s=>s!==m&&s!==m-1))return null;
  const n=E.length,T=Array.from({length:n+1},(_,i)=>Array.from({length:n+1},(_,j)=>i===0?(j===0?0:+(d[j-1]===m)):j===0?+(d[i-1]===m-1):E[i-1][j-1]));
  const L=cycle(T)?.slice(1);if(!L)return null;const j=L.indexOf(1);return L.slice(j).concat(L.slice(0,j)).join();
 }
 const orig=full(E);let near=0,shift=0;
 for(let a=0;a<N-1;a++)for(let b=a+1;b<N-1;b++){
  rev(E,a,b);const L=full(E);if(L){near++;if(L!==orig)shift++;}rev(E,a,b);
 }
 return [N,count,near,shift];
}
const out=[5,7,9,11,13,15,21,27,41,43].map(verify);
if(out.some(([n,a,b,c])=>a!==n||b!==3||c!==1))throw Error("carousel flip");
return out;

};
console.log(run());
```
