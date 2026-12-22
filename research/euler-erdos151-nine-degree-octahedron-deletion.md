# Octahedron deletion at degree nine

**Result.** In a vertex-minimal K₄-free graph of maximum degree nine without a two-coloring of edges excluding monochromatic triangles, the graph of four-page edges contains no octahedron. Here a page is a triangle on the given edge. This removes the closed surface in [Shannon’s catalog](https://github.com/eliottcassidy2000/math/commit/418708d1b0ac13b147a6d4493fd3e37162d0123e), not the three surfaces with boundary.

By the [five-page reduction](https://github.com/eliottcassidy2000/math/commit/93a38250f2644cedc9b586cdbf812d64c2c95291), page cap is four. Every vertex link is hostile, since a universally extensible link permits reinsertion of that vertex. Use the [nine-site atlas](https://github.com/eliottcassidy2000/math/commit/8c22151a903336b235e9d146393eb674f7cd211b). At a vertex v of an octahedron of four-page edges, the four neighbors inside the octahedron induce a 4-cycle in its link (a diagonal would give K₄), and all four have degree exactly four in this link. Filtering the atlas by these conditions gives a unique marked chart. Its four exterior arms are mutually independent, attach in pairs to the opposite pairs of the square, and are each adjacent to the one remaining neighbor z. The neighbor z has no adjacency to the square.

Delete all six octahedron vertices. Inductively color the exterior. Assign the three opposite vertex pairs bits 0,0,1. From an octahedron vertex v, color all four incident arm edges with its pair bit, and the edge to its local z with the other bit. For each interior edge use 1 if its endpoint pair bits are both 0, and 0 otherwise. Each interior face has colors 1,0,0. In a triangle with exactly two interior vertices, the exterior vertex is an arm at both (an exterior vertex z at one end has no adjacency to the other interior vertex). If their pair bits differ the two arms cut the triangle; if they agree they must both be 0, since the two 1-vertices are opposite and nonadjacent. The interior edge is then 1. A triangle with exactly one interior vertex corresponds to an arm–z edge in its reduced link, so its two new edges already differ. This exhausts the triangles. The argument does not require different local z labels to name the same vertex.

## Exact atlas filter

```js
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function canon(A){let n=A.length,col=A.map(pop);for(;;){let tags=A.map((s,i)=>col[i]+"|"+A.map((_,j)=>j).filter(j=>s>>j&1).map(j=>col[j]).sort((a,b)=>a-b).join(",")),names=[...new Set(tags)].sort(),C=tags.map(t=>names.indexOf(t));if(new Set(C).size===new Set(col).size){col=C;break}col=C}
 let groups=Array.from({length:Math.max(...col)+1},(_,k)=>A.map((_,i)=>i).filter(i=>col[i]===k)),p=groups.flat(),ends=[],z=0,best=null;for(let g of groups){z+=g.length;ends.push(z)}
 function step(i,g){if(i===n){let b=0;for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)b=b*2+(A[p[j]]>>p[k]&1);if(best===null||b<best)best=b;return}if(i===ends[g])g++;for(let j=i;j<ends[g];j++){[p[i],p[j]]=[p[j],p[i]];step(i+1,g);[p[i],p[j]]=[p[j],p[i]]}}
 if(A.every(s=>s===0))return 0;step(0,0);return best}
function cutdef(A){let n=A.length,m=A.reduce((r,x)=>r+pop(x),0)/2,max=0;for(let s=0;s<(1<<(n-1));s++){let cut=0;for(let i=0;i<n;i++)if(s>>i&1)cut+=pop(A[i]&~s);max=Math.max(max,cut);if(max>=m-1)return m-max}return m-max}
function edges(A){let E=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(A[i]>>j&1)E.push([i,j]);return E}


let L=[[]];
for(let n=0;n<9;n++){
 const M=new Map;
 for(const A of L)for(let X=0;X<1<<n;X++){
  if(A.some((a,i)=>(X>>i&1)&&(a&X)))continue;
  const B=A.map((a,i)=>a|((X>>i&1)<<n)).concat(X),k=canon(B);
  if(!M.has(k))M.set(k,B);
 }
 L=[...M.values()];
}

const answers=[];
for(const A of L) if(cutdef(A)>1&&A.every(a=>pop(a)<=4)){
 for(let s=0;s<512;s++)if(pop(s)===4&&A.every((a,i)=>!(s>>i&1)||(pop(a)===4&&pop(a&s)===2)))answers.push({A,s});
}
if(answers.length!==1)throw Error("wrong number of marked charts");
console.log(answers);
```

Archive splices: [cubic/FCC octahedral slab](https://github.com/eliottcassidy2000/math/commit/2fa733a5e0d865b842db4e77db5d42ca27298d2d), [rough-wheel twin partition](https://github.com/eliottcassidy2000/math/commit/09abb73357cb54c4c2c3b67745eb41e09c8bfc02), and [permutohedral cut/cycle split](https://github.com/eliottcassidy2000/math/commit/f22284c4100fe9f9a23169122e588acf11ce5143).