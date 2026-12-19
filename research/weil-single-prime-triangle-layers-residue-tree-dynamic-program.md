# Exact residue-tree optimizer for one-prime triangle layers

The [one-prime triangle normal form](https://github.com/eliottcassidy2000/math/blob/9287ccbb97f3ba4a84bedb3e7ec50238727b9edf/research/weil-projective-single-prime-triangle-normal-form-and-matching-loss.md) reduces the fractional optimum on the complete marked board to unit edges and half-weight triangles. The [nearest-cluster criterion](https://github.com/eliottcassidy2000/math/blob/5ca6f83ca323d678c2216b8e3db7ecdbb6d94960/research/absolute-shtuka-fractional-layer-nearest-cluster-criterion.md) detects when the simplest upper bound is attained. When sublevels compete, the actual optimum is still exactly computable by a bottom-up residue-tree table with just **two counts per node**.

Use doubled degree-one score so all charges are integral. The residue tree branches by successive p-adic digits with root depth zero; LCA depth between distinct labels is their difference valuation. At each node keep a table keyed by `(s,t)`: s free vertices and t disjoint two-vertex pieces waiting for the third vertex of a triangle. Everything else is finished or already represented in such a piece. A retained piece has paid the internal triangle edge once, in doubled score.

At a node of depth d, add the two counts of its children and their scores by convolution. With this pool one may:
- use two free vertices for a complete unit edge, charging 2d;
- use three free vertices for a full triangle, charging 3d;
- pair two free vertices into a retained piece, charging d;
- use one retained piece plus a free vertex to finish a triangle, charging 2d.

Any unused material is passed up. Each leaf starts at (1,0); the answer at the root is (0,0). Only initially retained pieces need be consumed at a node: creating and finishing one in the same node is equivalent to making a full triangle.

**Why arbitrary choices inside a pool work.** The algorithm deliberately does not check that the vertices in its local operations come from different children. If some come from the same child, d underprices their actual valuation, never overprices it. All material represented by a state is distinct; thus a table path giving no leftover items yields an actual packing with true score at least its table value. Conversely, take a triangle-normal optimal packing. A unit edge can be completed at its true LCA. A triangle with three distinct children at the LCA completes there. Otherwise two of its vertices have deeper LCA, where they create a retained piece; that piece is charged the correct internal value and finishes when it meets the remaining child. This reproduces the entire true score in the table. Thus the root optimum is exact. The same reasoning supports constructing an optimum by backtracking choices, not just computing its value.

The naive implementation has O(n²) states per node. Pairwise convolution across child tables costs O(n⁴) per merge; the four local operation counts can be enumerated in O(n⁴) per state. Unary nodes may be compressed while retaining their original depth, since there is no pair LCA on such a node and the completeness argument charges only actual LCAs. This is a polynomial-time algorithm in the input size, without searching the exponentially many packings or calling a generic matching routine. It does not rank extreme laws: deliberate underpricing can generate spurious lower scores and is justified only for the maximum.

## Exact cross-check

Run these routines on distinct nonnegative labels (shift all labels by a common integer if needed). On 360 boards of sizes 2 through 10 the residue-tree table agrees with unrestricted recursion over all partitions into pairs and triangles.

```js

function price(labels,p){
 const N=labels.length,B=N+1,root={ch:new Map(),d:0};
 const D=1+Math.ceil(Math.log(Math.max(...labels)+1)/Math.log(p));
 for(let x of labels){let u=root;for(let d=1;d<=D;d++){const r=x%p;x=Math.floor(x/p);if(!u.ch.has(r))u.ch.set(r,{ch:new Map(),d});u=u.ch.get(r);}}
 function set(M,k,v){if(!M.has(k)||M.get(k)<v)M.set(k,v);}
 function f(node){
  if(!node.ch.size)return new Map([[B,0]]);
  let A=new Map([[0,0]]);
  for(const ch of node.ch.values()){const Z=new Map();for(const [k,v] of A)for(const [j,w] of f0(ch))set(Z,k+j,v+w);A=Z;}
  const R=new Map();
  for(const [k,v] of A){const s=Math.floor(k/B),t=k%B;
   for(let x=0;x<=Math.min(s,t);x++)
    for(let z=0;3*z<=s-x;z++)
     for(let q=0;2*q<=s-x-3*z;q++)
      for(let u=0;2*u<=s-x-3*z-2*q;u++)
       set(R,B*(s-x-3*z-2*q-2*u)+t-x+u,v+node.d*(2*x+3*z+2*q+u));
  }
  return R;
 }
 const memo=new Map();function f0(q){if(!memo.has(q))memo.set(q,f(q));return memo.get(q);}
 return f0(root).get(0);
}
function brute(y,p){
 const w=(a,b)=>{let d=Math.abs(a-b),s=0;while(d%p===0){s++;d/=p;}return s;};
 function f(A){if(!A.length)return 0;const [a,...B]=A;let m=-Infinity;
 for(let j=0;j<B.length;j++){
  m=Math.max(m,2*w(a,B[j])+f(B.filter((_,i)=>i!==j)));
  for(let k=j+1;k<B.length;k++)m=Math.max(m,w(a,B[j])+w(a,B[k])+w(B[j],B[k])+f(B.filter((_,i)=>i!==j&&i!==k)));
 }return m;
 }return f(y);
}
let cases=0;
for(let n=2;n<=10;n++)for(let k=0;k<40;k++){const y=[];for(let j=0;j<n;j++)y.push(59*j+((j+1)*(k+1)*(k+13))%57);
 const p=[2,3,5,7,11][k%5],a=price(y,p),b=brute(y,p);if(a!==b)throw Error([n,k,p,a,b]);cases++;}
if(cases!==360)throw Error('cases'); console.log(cases);
```

[Marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md): the two counts distinguish free coordinates from already committed pairs. [Shared multiscale probes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md): a partly assembled triangle must keep the same pair at its second LCA, so independent maxima on levels are not accepted. [Local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md): the two-count local interface nonetheless gives the global optimum, because any lost valuation can be recovered by routing each piece through its correct LCA. This is one prime on a complete board, not the all-prime odd-cycle runner-up or arithmetic gluing.
