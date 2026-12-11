# Exact positive weight caps for triangle, tetrahedron, and five-row joins

The [simplex factor-join carry](https://github.com/eliottcassidy2000/math/commit/1b09685fad1512f6dd580591c2b6dfb10d743c76) used a positional construction with weights up to 4,096 to make one quadratic coefficient identify any tetrahedral join. The exact universal positive integer cap is **8**, not just on one example but for the entire join-tree scheme. For ranks 2,3,4,5 the exact caps are **2,4,8,19**. Also, at ranks 3 and 4 the optimum cap on a circuit of odd length with unrestricted local matching is one larger: 5 and 9, respectively.

Here a palette is the list of positive coefficients of one variable on its r distinct factor occurrences. Two palettes A,B are compatible if the r! integer dot products A·B_pi are distinct. This is the all-distinct optimization version of [permutation dot products](https://arxiv.org/abs/2601.12445), whose general lower bound on the number of distinct outputs addresses a different question.

## Why full matching governs all partial joins

A collision between two bijections on the same selected subsets of the two palettes would extend to a full collision by using exactly the same bijection on the two complements. Consequently a compatible pair decodes every possible separator without additional checking. Assign the two palettes to the two parity classes of the join tree, and assign a palette's distinct weights to its factor occurrences in any order. Factor incidences for different variables are separate coefficients, so this assignment is legal even when variables share factors. Full matching is a possible local join (two disjoint factor-occurrence sets), proving necessity of this cap for universal schemes. The proof does not require every *individual* join tree to use its universal cap.

Witnesses:

    rank  A                B                 cap
    2     (1,2)            (1,2)               2
    3     (1,2,3)          (1,2,4)             4
    4     (1,2,3,5)        (1,2,7,8)           8
    5     (1,2,10,18,19)    (1,3,12,13,16)     19

Each palette can be sorted and independently translated to have minimum 1. Sorting only relabels matching permutations; translation adds a constant to every dot product. Repeated entries would tie two permutations, so the resulting search is exhaustive among strictly increasing lists. The replay certifies failure at 3,7,18 in the last three ranks. The largest lower-bound search includes 2,833,390 unordered normalized pairs at rank 5 and cap 18. Rank 2 at cap 1 is immediately impossible.

## An odd-cycle obstruction already at the weight level

For a given cap make the compatibility graph on the normalized palettes. At rank 3 and cap 4 it has only two edges and is bipartite. At rank 4 and cap 8 it has 35 vertices and 20 edges and is also bipartite, by the exact replay. Any odd cycle of required full decoders would give a closed odd walk in that graph, so is impossible at the tree cap. At cap 5 in rank 3 the palettes (1,2,3), (1,2,4), (1,2,5) form a triangle. At cap 9 in rank 4 the triangle is (1,2,6,9), (1,3,4,7), (1,3,6,8). Three-color the desired odd cycle and use those palettes. This is a coefficient assignment for full local permutation reads. It does not claim that an arbitrary cycle of overlapping factor simplices has a rainbow coloring or that all local permutations satisfy a global holonomy constraint. In particular it is separate from the shared-two-factors parity obstruction.

## Exact replay (integer arithmetic)

```js
const P = x => x.length
  ? x.flatMap((v,i) => P(x.filter((_,j)=>i!==j)).map(t=>[v,...t]))
  : [[]];
function palettes(r,M) {
  const v=[];
  function f(a,j) {
    if(a.length===r){v.push(a);return;}
    for(let i=j;i<=M-r+a.length+1;i++)f([...a,i],i+1);
  }
  f([1],2);
  return v;
}
function test(r,M,witness,expected) {
  const perm=P(Array.from({length:r},(_,i)=>i)), marks=new Int32Array(r*(M+2)**2+1);
  let tag=0;
  function ok(a,b) {
    // By rearrangement, the range is max minus reversed dot product.
    let width=0;
    for(let i=0;i<(r>>1);i++)width+=(a[r-1-i]-a[i])*(b[r-1-i]-b[i]);
    if(width<perm.length-1)return false;
    ++tag;
    for(const p of perm){
      let z=0;
      for(let i=0;i<r;i++)z+=a[i]*b[p[i]];
      if(marks[z]===tag)return false;
      marks[z]=tag;
    }
    return true;
  }
  const v=palettes(r,M), g=v.map(()=>[]);
  let es=0, pairs=0;
  for(let i=0;i<v.length;i++)for(let j=i;j<v.length;j++){
    ++pairs;
    if(ok(v[i],v[j])){g[i].push(j);g[j].push(i);++es;}
  }
  if(es!==expected)throw Error([r,M,es]);
  if(witness && !ok(...witness))throw Error("witness");
  const c=v.map(()=>0);
  for(let i=0;i<v.length;i++)if(!c[i]){
    c[i]=1;const stack=[i];
    while(stack.length){
      const j=stack.pop();
      for(const k of g[j]){
        if(c[k]===c[j])throw Error("not bipartite");
        if(!c[k]){c[k]=-c[j];stack.push(k);}
      }
    }
  }
  return {pairs,ok};
}
const a=test(3,3,[[1,2,3],[1,2,4]],0);
const b=test(4,7,[[1,2,3,5],[1,2,7,8]],0);
const f=test(5,18,[[1,2,10,18,19],[1,3,12,13,16]],0);
if(f.pairs!==2833390)throw Error(f.pairs);
for(const [r,M,v,es] of [
  [3,4,[[1,2,3],[1,2,4],[1,2,5]],2],
  [4,8,[[1,2,6,9],[1,3,4,7],[1,3,6,8]],20]
]){
  const {ok}=test(r,M,null,es);
  if(!ok(v[0],v[1])||!ok(v[1],v[2])||!ok(v[2],v[0]))throw Error("triangle");
}
```
