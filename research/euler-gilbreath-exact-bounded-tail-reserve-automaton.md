# The exact binary-tail reserve as a finite automaton

The [three-append theorem and four-append obstruction](https://github.com/eliottcassidy2000/math/blob/2ab2af69c64200eb5fa05046f568a1b9ce93cf9f/research/gilbreath-three-step-sigma-fibonacci-four-step-universal-barrier.md) concern the full expanding aperture. For bounded positive inputs there is another exact interface: retain the **vector of all future heights at one depth**, scan the old binary tail, then evaluate the last finite difference triangle. The input never needs an entire tuple of intermediate edges.

Fix a height cap G and horizon k; let v=(v1,...,vk) at the start of the binary tail, with all coordinates in 0..G. Reading an old binary driver b sends v to
```
(|v1−b|, |v2−v1|, ..., |vk−v_(k−1)|).
```
At the end of the old edge, the successive k bottom heights are the left column in the finite absolute-difference triangle on v. Indeed each future edge extends one site farther than the preceding one, so closing the strip is just a triangular sweep. Mark each state bad if one of these bottom values is greater than one.

The least sufficient number of old 1s, **uniformly over all incoming height vectors**, is one plus the maximum number of 1-labeled edges on a directed walk ending in a bad state. A 0-labeled transition costs zero. The binary zeros can occur anywhere; no order or distribution assumption is made. Since every bad-ending path is itself a finite word and can start at any allowed vector, the answer is sharp in this arbitrary-vector model. A prime-derived height vector may have further constraints, so sharpness does not automatically transfer to primes.

| G | k=1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| 3 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
| 4 | 3 | 5 | 5 | 9 | 9 | 9 | 9 | 17 |
| 5 | 4 | 7 | 7 | 13 | 13 | 14 | | |
| 6 | 5 | 9 | 9 | 17 | 17 | 17 | | |

At G=4,k=8, for instance, 17 ones suffice, versus 90 under the [simple Pascal-support bound](https://github.com/eliottcassidy2000/math/blob/2aba011792ffe2740ff71b1d26d96d26af53472a/research/euler-gilbreath-pascal-multistep-binary-reserve.md). The table has dyadic plateaus but is not a universal dyadic law: G=5 increases again at k=6. Unlike the unbounded-aperture obstruction, all coordinates stay in 0..G.

## Exact replay

Reverse relaxation gives the largest achievable weight from each state to the bad set. Every finite label witnessed by the algorithm comes from an actual directed walk. At termination the labels dominate every such walk by the edge inequalities. Thus agreement determines the exact optimum without an optimization library. The simple Pascal-support theorem ensures finiteness (apply it already at depth zero to the supplied incoming vector). The replay includes a positive-cycle check for independently diagnosing an erroneous state construction.

```js
function reserve(G,K){
 const B=G+1,N=B**K,H=Array.from({length:2},()=>new Int32Array(N).fill(-1)),
       J=Array.from({length:2},()=>new Int32Array(N)),D=new Int32Array(N).fill(-1),Q=[];
 const P=Array.from({length:K},(_,i)=>B**i);
 for(let u=0;u<N;u++){
  let v=P.map(w=>Math.floor(u/w)%B);
  for(let b=0;b<2;b++){
   const a=v.reduce((s,x,i)=>s+Math.abs(x-(i?v[i-1]:b))*P[i],0);
   J[b][u]=H[b][a];H[b][a]=u;
  }
  for(let j=0;j<K;j++){
   if(v[0]>1){D[u]=0;Q.push(u);break;}
   for(let k=0;k<K-j-1;k++)v[k]=Math.abs(v[k+1]-v[k]);
  }
 }
 let best=0;
 for(let i=0;i<Q.length;i++){
  const u=Q[i];
  for(let b=0;b<2;b++)for(let v=H[b][u];v>=0;v=J[b][v])if(D[v]<D[u]+b){
   D[v]=D[u]+b;best=Math.max(best,D[v]);Q.push(v);
   if(best>=N)throw Error("positive cycle reaching a bad state");
  }
 }
 return best+1;
}
const A=[[1,1,1,1,1,1,1,1],[2,3,4,5,6,7,8,9],[3,5,5,9,9,9,9,17],[4,7,7,13,13,14],[5,9,9,17,17,17]];
for(let r=0;r<A.length;r++)for(let i=0;i<A[r].length;i++)if(reserve(r+2,i+1)!==A[r][i])throw Error("table");
```

This turns the finite reserve question into a weighted reachability problem on a marked tensor of bounded heights. The infinite prime-side task is still to recharge the required number of binary ones from actual consecutive gaps.
