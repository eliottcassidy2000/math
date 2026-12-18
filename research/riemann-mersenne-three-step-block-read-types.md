# Three-step rainbow blocks have two sharply different read palettes

Extend the [disjoint swap cubes](https://github.com/eliottcassidy2000/math/blob/56f17bd0153beaa032edd8081501b0ea8fefb611/research/hardy-mersenne-rainbow-disjoint-swap-cubes.md) on an odd Mersenne board. Partition a fixed rainbow order into consecutive blocks, then permute steps only inside blocks. The direct packing metric is the sum of the block metrics, and a named triangle read depends on only one block. To see this, express a within-block permutation by adjacent swaps. For any layer, each swap changes the packing only on the fixed half-open physical interval for its block, by the interval inverse. The supports of different blocks are disjoint even if their internal permutations involve the pivot.

For a **three-step block**, group reads that have the same output on all six possible orders, up to complement. A fault by type can affect all copies of that read together. There are exactly two possibilities, decided by the parity of the three cyclic gaps *among the step exponents*, not by the physical size of the block:

| Exponent gaps | Informative types | Clean minimum | One erased type | One wrong type | Two wrong types |
|---|---:|---:|---:|---:|---:|
| All three odd | 15 | 3 | 6 | 9 | 15 |
| One odd, two even | 7 | 4 | Impossible | Impossible | Impossible |

For the sparse palette two pairs of orders each differ at only one type, so even reading the whole bank cannot tolerate an erasure by type. For the rich palette the exact cost for target distances 1 through 5 is 3d, and distance 6 is impossible. Independently failing physical addresses with the same truth table are another model and are not covered by this impossibility.

## Small interval calculation proves the all-length claim

Use the [all-odd interval inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/ba166b967b5592f174b52372625f29db1e6a0d46/abstract-concepts/mersenne-rainbow-leave-all-odd-lengths-exact-interval-inverse.md), and write the block labels in cyclic exponent order. On a pivot layer inside the block, rescale so its own step has length one. The other two lengths are even. Relative to the fixed block start, the pivot begins at an even offset (the sum of the preceding even lengths). The inverse selects only even-relative-exponent intervals, at odd physical offsets before the pivot and even ones after it. Divide lengths by two and discard the pivot: the odd offsets before are 2t+1, the even offsets after 2t+2, with t indexing the compressed intervals. It suffices to use lengths 1,2 for the other two steps. This preserves the order of all subset-sum endpoints, since the original lengths are distinct powers of two. Thus it preserves the palette even if actual multiplicities differ.

For a layer outside the block, the pivot and normalization are fixed. All three lengths are even and the block starts at an odd offset in the normalized clock. Compress to lengths 1,2,4 in rank order and keep only the even-relative-exponent colors. Within any exponent gap, moving the layer to the next address changes all colors at once and leaves the rank order fixed, so it does not change the palette up to complement. Test the first layer after the earlier pivot in each gap, including hypothetical ones if that gap is empty: the earlier pivot becomes the largest of the three, has even relative exponent m−1, and the other two colors flip. These nonpivot palettes add nothing, as checked by the constant-size computation below. The only remaining inputs are the four parity patterns of three positive gaps that sum to an odd integer.

For disjoint blocks, fixed read-type budgets for any target distance add, because two global states may differ in only one block and the supports of the blocks do not overlap. In particular a sparse block cannot borrow other blocks' triangles to repair a grouped fault. This is a named packing observer, not an affine-class observer.

```js
const W=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const canon=y=>Math.min(y,63^y);
function palette(g){
 const ans=new Set(), extras=new Set();
 for(let i=0;i<3;i++){
  const a=(i+1)%3,b=(i+2)%3,E=[0,0,0],L=[0,0,0];
  E[a]=1^(g[i]&1);E[b]=1^((g[i]+g[a])&1);L[a]=1;L[b]=2;
  for(let side of [0,1])for(let t=0;t<3;t++){
   let s=0;
   for(let k=0;k<6;k++){
    let x=0,past=false;
    for(let u of W[k]){
     if(u===i){past=true;continue;}
     if(x<=t&&t<x+L[u]&&+past===side&&E[u])s|=1<<k;
     x+=L[u];
    }
   }
   if(canon(s))ans.add(canon(s));
  }
  E[i]=1;E[a]^=1;E[b]^=1;L[i]=4;
  for(let t=0;t<7;t++){
    let s=0;
    for(let k=0;k<6;k++){
     let x=0;
     for(let u of W[k]){
      if(x<=t&&t<x+L[u]&&E[u])s|=1<<k;
      x+=L[u];
     }
    }
    if(canon(s))extras.add(canon(s));
  }
 }
 if([...extras].some(x=>!ans.has(x)))throw Error("nonpivot");
 return [...ans].sort((a,b)=>a-b);
}
const pairs=[];for(let j=0;j<6;j++)for(let i=0;i<j;i++)pairs.push([i,j]);
const want=[[3,6,9,12,15,0],[4,0,0,0,0,0],[4,0,0,0,0,0],[4,0,0,0,0,0]];
for(const [k,g] of [[1,1,1],[1,0,0],[0,1,0],[0,0,1]].entries()){
 const A=palette(g),best=Array(6).fill(Infinity);
 for(let s=1;s<1<<A.length;s++){
  const B=A.filter((_,i)=>s>>i&1);
  const d=Math.min(...pairs.map(([u,v])=>B.reduce((n,x)=>n+(((x>>u)^(x>>v))&1),0)));
  for(let i=0;i<d;i++)best[i]=Math.min(best[i],B.length);
 }
 if(best.map(x=>Number.isFinite(x)?x:0).join()!==want[k].join())throw Error(g);
 console.log(g,A,best);
}
```
