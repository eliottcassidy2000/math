# The sixfold book barrier admits a ten-percent insertion at its sharp cap

December 12, 2026. [Hadamard's 81-point tensor obstruction](https://github.com/eliottcassidy2000/math/blob/ecd2300c08300be5846180c22df2f23a2eadb93b/05-knowledge/results/hadamard_erdos600_81_point_sixfold_insertion_barrier_20261212.md) shows that an r-page graph can rule out every insertion below cap 6r. At cap 6r the same examples admit a simultaneous, deletion-free insertion of exactly one tenth their old edge count, uniformly in tensor dimension. This distinguishes a sharp threshold obstruction from an obstruction to any substantial gain once the critical cap is reached.

## One coordinate does the work

Use the affine polar graph on F₃⁴ with Q(x)=x₁x₂+x₃²+x₄². Its degree is 20 and its pair codegrees are 1 for neighbors and 6 for distinct nonneighbors. Split the vertices into nine fibers of the map x↦(x₁,x₂). Each fiber is an old independent set of size nine: if the first two difference coordinates vanish, the norm x₃²+x₄² vanishes only when both remaining coordinates vanish.

Add one undirected 9-cycle inside each fiber. These are all new edges, and exactly 81 are added to 810 old edges.

- **New edge xy.** It lies inside one fiber, so x,y already have exactly six old common neighbors. A mixed new/old witness is impossible: any new neighbor of either endpoint lies in their fiber, and the old graph has no edges inside that fiber. A witness new to both would make a triangle in a 9-cycle, also impossible. Its book stays exactly six pages.
- **Old edge xy.** Its endpoints lie in different fibers. No witness can be new to both, and each endpoint has just two new neighbors; there are therefore at most four mixed witnesses on top of the old page. The old book has at most five pages (the replay attains five).

Now in the categorical j-fold product replace the first factor by this expanded graph, leaving the other factors unchanged. A new product edge has its only nonoriginal adjacency in the first coordinate, while each other coordinate is an old neighboring pair with one common neighbor. Common-neighbor counts multiply, so its book is exactly six; old edges still have at most five. Replacing each address by r independent twins multiplies all these counts by r. The edge ratio is 22/20, from the degree ratio of the first factor, independent of j and r. Since the original tensor family forbids even a single insertion below cap 6r, this bulk operation attains the sharp cap.

## How many individually cheap candidates are there?

For an old address with a equal coordinates and b anisotropic coordinates relative to another address, normalized codegree is 20^a 6^b. Thus for distinct addresses the unordered candidate count below a budget Wr is obtained by summing the multinomial ledger over 1≤a+b and 20^a 6^b≤W, then multiplying the per-vertex count by half the graph order. For fixed W≥6 as j grows, the ratio of candidate count to old edge count is a polynomial in j of degree floor(log₆ W), eventually exactly (twins with identical addresses then exceed the budget). At W=6 the ratio is exactly 3j. This counts individually eligible nonedges only, not a simultaneous schedule. The construction above supplies a certified simultaneous subset with ratio 1/10.

## Exact base replay

```js
function verify(){
const V=Array.from({length:81},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)%3,Math.floor(i/27)]);
const Q=x=>((x[0]*x[1]+x[2]*x[2]+x[3]*x[3])%3+3)%3;
const old=(i,j)=>i!==j&&Q(V[i].map((v,h)=>v-V[j][h]))===0;
const same=(i,j)=>i%9===j%9;
const near=(i,j)=>same(i,j)&&[1,8].includes(Math.abs(Math.floor(i/9)-Math.floor(j/9)));
const E=(i,j)=>old(i,j)||near(i,j);
let edges=0,added=0,oldMax=0;
for(let i=0;i<81;i++)for(let j=i+1;j<81;j++){
  if(!E(i,j))continue;
  const C=V.reduce((s,_,h)=>s+Number(E(i,h)&&E(j,h)),0);
  if(old(i,j)){if(C<1||C>5)throw Error("old cap");oldMax=Math.max(oldMax,C);edges++;}
  else {if(C!==6)throw Error("new cap");added++;}
}
if(edges!==810||added!==81)throw Error("edge totals");
return {edges,added,oldMax};
}
console.log(verify());
```

This result concerns the explicit nonextremal obstruction family. It does not show that the same augmentation is available for extremizers of Erdős #600.
