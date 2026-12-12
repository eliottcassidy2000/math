# Exact index-three and index-nine thresholds for triangle-free ternary gluing

2026-12-12. In the depth-d lexicographic ternary tournament let G_d be the independent cyclic rotations at internal nodes, identified in the [Moore cycle result](https://github.com/eliottcassidy2000/math/commit/0018ce963d8f90943c8239a0554bada55cfe5ec8). Let d≥2. Overlay a connected undirected triangle-free graph X on the leaves, and let H be its common symmetry group with the tournament.

**The minimum index [G_d:H] is 3.** Up to rotating the root branches, the unique maximizer is the complete bipartite graph between one root branch and the union of the other two. **If H must also be transitive on the leaves, the minimum index is 9.** At depth three the latter keeps 177,147 of the 1,594,323 symmetries, versus at most 27 for a connected Moore cycle.

## Proof

Full symmetry and connectedness force all cross-root edges, hence a triangle. Every index-three subgroup is the kernel of a nonzero character to C₃: its coset action has cyclic image of order three. Such characters are exactly linear combinations of the depth sums of local rotations. In G_d=G_(d−1)³⋊C₃ the three restrictions to the sections must agree by conjugation with the root rotation, and induction gives the list.

If the character involves any lower depth, the stabilizer of a pair in different root branches already maps onto C₃: rotate at that lower depth in the third root branch. Because G_d acts transitively on cross-root pairs, its kernel still acts transitively on them, by correcting any moving element with an element of the stabilizer. Thus that kernel cannot preserve a connected triangle-free X. The sole surviving index-three subgroup is the root fixer. It acts transitively on the cross edges between any two given root branches, so every linked pair of branches has complete bipartite adjacency. The three branches must themselves be linked in a path to avoid a triangle. Any internal branch edge would make a triangle with a point in its neighboring branch, so there are none. This proves uniqueness.

The root fixer is not transitive. The next possible index is nine since G_d is a 3-group. Label the nine depth-two prefixes as residues mod 9 with the root digit least significant. Join neighboring prefixes in the 9-cycle by complete bipartite blocks and leave each prefix independent. This graph is connected and triangle-free. The subgroup of arbitrary sections below level two together with the 9-odometer is transitive, preserves the graph, and has index |G₂|/9=81/9=9. The lower bound gives exact equality.

## Excluding quadrilaterals immediately limits the local rotations

Suppose H is transitive, X connected, and X has no 4-cycle. Its bottom local subgroup K, the kernel of the action on depth-(d−1) prefixes, has at most three elements. Indeed K is a vector space of ternary rotations. Its coordinate maps to C₃, one per bottom block, are either all zero or all nonzero by block transitivity. If two linked blocks have independent coordinate maps, the projection of K onto them is all of C₃². One edge generates a complete bipartite graph and hence a 4-cycle. Thus if K is nonzero, linked coordinates are proportional. The contracted block graph is connected, so all coordinates are proportional. They jointly identify K, giving dim K≤1. In particular |H|≤3|G_(d−1)|, at most 243 at depth three. This upper bound is not asserted sharp.

For #592, this identifies the exact finite point at which a connected triangle-free overlay can stay homogeneous while preserving local freedom. The blow-up has quadrilaterals, unlike the Moore cycle. Iterating complete joins is not an ordinal proof: replacing a fiber on a base triangle by any internal edge makes a K₄. A lift on Darby's host needs a different cross-fiber rule.

```js
const ok=x=>{if(!x)throw Error("failed")};
const G=[];
for(let a=0;a<3;a++)for(let b=0;b<27;b++){
 const c=[b%3,(b/3|0)%3,b/9|0];
 const p=Array.from({length:9},(_,x)=>(x%3+a)%3+3*((x/3|0)+c[x%3])%9);
 G.push({p,a,s:c.reduce((u,v)=>u+v,0)%3});
}
const edges=[];for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)edges.push([i,j]);
const ids=new Map(edges.map(([i,j],id)=>[i*9+j,id]));
function ei(i,j){return ids.get(Math.min(i,j)*9+Math.max(i,j));}
function connected(n,has){const v=new Set([0]);for(let i of v)for(let j=0;j<n;j++)if(i!==j&&has(i,j))v.add(j);return v.size===n;}
let banks=0, wins=[];
for(const [a,b] of [[1,0],[0,1],[1,1],[1,2]]){
 const H=G.filter(g=>(a*g.a+b*g.s)%3===0),cls=Array(36).fill(-1);let z=0;
 for(const [k,[i,j]] of edges.entries())if(cls[k]<0){for(const {p} of H)cls[ei(p[i],p[j])]=z;z++;}
 for(let m=0;m<(1<<z);m++){
  const has=(i,j)=>(m>>cls[ei(i,j)])&1;
  let tri=false;for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++)if(has(i,j)&&has(i,k)&&has(j,k))tri=true;
  if(!tri&&connected(9,has))wins.push([a,b]);banks++;
 }
}
ok(wins.length===3&&wins.every(([a,b])=>a===1&&b===0));
for(let d=2;d<=5;d++){
 const n=3**d, has=(i,j)=>[1,8].includes(((i%9)-(j%9)+9)%9);
 for(let i=0;i<n;i++){let deg=0;for(let j=0;j<n;j++)deg+=Number(has(i,j));ok(deg===2*n/9);}
 for(let i=0;i<9;i++)for(let j=0;j<9;j++)for(let k=0;k<9;k++)ok(!(has(i,j)&&has(j,k)&&has(k,i)));
 ok(connected(n,has));
}
console.log({indexThreeGraphBanks:banks,optima:wins.length,depths:[2,3,4,5]});
```
