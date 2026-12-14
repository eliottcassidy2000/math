# Two affine output bits for the blind compacted suffix

[Hadamard’s repeated-column theorem](https://github.com/eliottcassidy2000/math/blob/4e2e296e22e738c807f7afce65392bf336aa07ec/research/gilbreath_compacted_deletion_affine_repeated_columns_20261214.md) rules out a fixed one-bit XOR after two compacted deletions on the deepest 58-label suffix-decision bank (depth 44, offset 3, width 7). Two affine outputs are different: each endpoint may have several possible emitted vectors, provided an opposite endpoint cannot emit any of them. The decoder has the trusted block, but neither side sees the deletion positions. Exactly the stated number of taps is deleted.

| Exactly deleted | Optimal raw taps with two affine outputs | Affine output |
| ---: | ---: | --- |
| 2 | **4**, four optimal supports | Keep both survivors |
| 3 | **7** | Keep first and last of four survivors |

All four first-row supports, in increasing order, are (35,36,81,129), (35,36,125,129), (39,47,132,137), and (39,87,132,137). For three deletions choose (11,26,30,35,47,81,125). There is also a compressive six-tap witness for two deletions: use (46,49,64,76,112,131) and keep survivor positions 0 and 3. Its first output is deletion-invariant on every endpoint and separates four of the six conflicts. The second need be invariant only on the remaining two. This edge-local conditioning is a general way around the globally repeated-column constraint. With one output bit disjoint nonempty output sets must both be singletons; with two they need not be.

## Exact test

For each opposite-decision pair, form the two sets of words surviving exactly b deletions. For a linear output map L with kernel K, the images of the sets are disjoint iff no cross difference is in K. Affine constants cancel. This also applies across different possible deletion locations and without a fixed syndrome for each endpoint. An affine map of rank 2 from three survivor bits has a one-dimensional kernel (seven choices); a lower-rank separating map could always be extended to rank 2. From two bits only the zero kernel need be tested. For two deletions three raw taps leave one survivor bit and would contradict the one-bit impossibility. For three deletions five raw taps leave two survivors: directly testing every five-tap bank rules out this case. Six taps leave three survivors; the replay rules out all seven kernels. Seven taps with the explicit selection above suffice.

General algorithm: for each possible pair of ordered binary prefixes, store the kernels compatible with *some* completion of that pair. These tables are small: there are 4^k pairs of complete k-bit words. When choosing physical taps, intersect the prefix masks across all conflict pairs. A zero intersection prunes soundly (the completions were allowed to vary per pair); the terminal test is exact. This is not a claim about other window depths, full shapes, or predecessor transport.

## Affine lower bound with simultaneous unknown flips

This argument is independent of the finite replay. Suppose the compacted word can also suffer t unflagged bit flips and the fixed affine encoder has rank r. Choose r independent encoder columns as an output coordinate basis. Every clean cross-difference must have basis weight at least 2t+1: otherwise split its nonzero coordinates into two sets of size at most t, and flip those independent input slots at the respective endpoints. The two damaged emissions coincide. Thus r≥2t+1 whenever there is a conflict.

At the borderline r=2t+1, every cross-difference has to be the *same* vector, the sum of all basis columns, even when the two deletions differ. Compose with any linear functional nonzero on that vector. This yields a single fixed affine bit that solves the **pure deletion** problem. Consequently if pure deletion has no scalar affine solution, any affine encoder for the combined problem has rank at least 2t+2. In particular on this fixed chart two blind deletions plus one unflagged flipped survivor require **at least four** affine output bits, regardless of raw tap count. No claim of a rank-four upper bound is made. Boolean non-affine bits are not subject to this rank proof.

## Archive draws

- [Periodic Hadwiger palette/gluing audit](https://github.com/eliottcassidy2000/math/commit/fde0dc637d81397de2b857e61d1e993ba11231bc): local compatibility cannot substitute for the joint palette. Here the kernel must be shared over all pairs.
- [Petersen/Kneser fractional coloring](https://github.com/eliottcassidy2000/math/commit/744cd2b3cb1065ce3ce29de674b9544f4bff9c17): retaining a *set* of available colors rather than one point motivates disjoint image sets.
- [Tournament Pfaffian extremizer audit](https://github.com/eliottcassidy2000/math/commit/1bc7f29d8283fea62f0c9c4bc4c3ea63cb4c1fdc): one extremizer need not represent the optimum family, so keep the complete four-support census.

## Replay

Prepend `shapes()` from [the pinned shape enumerator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js) and `haz()` from [Euler’s pinned diagnostic](https://github.com/eliottcassidy2000/abstract-structures/blob/08c4e44496c11a8bd1d552f4171dfeeb0ab80a8d/cards/marked-ray-escape/gilbreath-cap14-suffix-hazard-noisy-taps.md), omitting their driver statements. Append:

```js
function search(C,k,k0){
 const Q=1<<k0,code=(1<<(2*k))-1,all= k0===2?1:254;
 function ball(x){let S=0;function r(i,l,s){if(!l){S|=1<<s;return;}for(let j=i;j+l<=k;j++)r(j+1,l-1,(s<<1)|(x>>(k-1-j)&1));}r(0,k0,0);return S;}
 const balls=Array.from({length:1<<k},(_,i)=>ball(i)), d=Array.from({length:k+1},(_,i)=>new Uint8Array(1<<(2*i)));
 for(let i=0;i<=code;i++){
  let a=0,b=0;for(let j=k-1;j>=0;j--){a=(a<<1)|(i>>(2*j)&1);b=(b<<1)|(i>>(2*j+1)&1);}
  let A=balls[a],B=balls[b];if(A&B)continue;
  for(let t=0;t<Q;t++)if(all>>t&1){let T=0;for(let r=0;r<Q;r++)if(B>>r&1)T|=1<<(r^t);if(!(A&T))d[k][i]|=1<<t;}
 }
 for(let i=k;i>0;i--)for(let j=0;j<d[i].length;j++)d[i-1][j>>2]|=d[i][j];
 const pre=Array.from({length:k+1},()=>new Uint16Array(6)),path=[],vis=Array(k+1).fill(0);let win=[];
 function go(i,at,L){vis[i]++;if(i===k){win.push(path.slice());return false;}
  const old=pre[i],nxt=pre[i+1],tool=d[i+1];
  for(let t=at;t+k-i<=C.length;t++){
   const z=C[t];let good=L;
   for(let e=0;e<6;e++){
    const u=(old[e]<<2)|(z>>(2*e)&3);
    nxt[e]=u;good&=tool[u];if(!good)break;
   }
   if(good){path.push(t);if(go(i+1,t+1,good))return true;path.pop();}
  }return false;
 }go(0,0,all);return {k,win,vis};
}
const {G,R,pairs}=haz(shapes(),58,7,44,3);
const E=pairs.filter(([a,b])=>R[a][0]!==R[b][0]||R[a][1]!==R[b][1]);
if(E.length!==6)throw Error("conflicts");
const U=G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]));
const C=Array.from({length:171},(_,i)=>E.reduce((s,[a,b],e)=>s|((U[a][i]|U[b][i]<<1)<<(2*e)),0));
const four=[[35,36,81,129],[35,36,125,129],[39,47,132,137],[39,87,132,137]];
if(JSON.stringify(search(C,4,2).win)!==JSON.stringify(four)||
 search(C,5,2).win.length||search(C,6,3).win.length)throw Error("optima");
function sel(T,b,P){
 const X=U.map(w=>{
  const O=new Set;
  function go(i,v){if(v.length===T.length-b){O.add(P.map(p=>v[p]).join(""));return;}
   for(let j=i;j+T.length-b-v.length<=T.length;j++)go(j+1,[...v,w[T[j]]]);}
  go(0,[]);return O;
 });
 return E.every(([a,b])=>[...X[a]].every(z=>!X[b].has(z)));
}
if(!sel([11,26,30,35,47,81,125],3,[0,3])||!sel([46,49,64,76,112,131],2,[0,3]))throw Error("witness");
console.log("exact four and seven taps; rank-three compound obstruction is theoretical");
```
