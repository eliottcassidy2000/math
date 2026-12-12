# Erdős #151 sidecar: two extra reds on a ternary relation plane

**Status: PROVED plane identity; FINITE-EXACT local census.** This does not determine the unrestricted red budget of the 81-vertex host or settle #151.

The [connected degree-16 example](erdos151_ternary_degree16_connected_orbit_exact_red_budget_erdos_20261212.md) has a pure triangle on every line in a direction. Each mixed relation on three directions spans an affine plane. Its three parallel classes of pure lines and its two mixed translation orbits give nine triangles apiece. The graph on the plane is K_(3,3,3): the cosets of the missing fourth direction are its parts. Here a palette is legal if every triangle has one or two reds. Lagrange's [one-extra classification](lagrange_erdos151_tripartite_one_extra_red_anchor_20261212.md) says its three doubled triangles form one coordinate line in the cube of triangles. That conclusion does **not** iterate to two extra reds.

## Exact plane balance

Fix one affine plane and **one** of the two mixed orbits restricted to that plane. Every edge in each of its three directions occurs exactly once among those nine mixed triangles: the translation group of order nine acts freely on the triangles and regularly on the edges of each fixed direction. The nine pure triangles also cover the same 27 edges exactly once. Thus each of the three nine-triangle families counts the same number of reds. Subtract nine to obtain the exact trade: each mixed family has exactly as many doubled triangles as the pure family **in that plane**. In particular, outside the planes containing a marked doubled pure line, every mixed triangle is tight. A global orbit sum alone does not imply that localization.

This is the grouping step in the [October stopped-current frontier](https://github.com/eliottcassidy2000/math/blob/99fc8d7cbe459afa65b9fca745a6d13e36567a7b/05-knowledge/results/root_frontier_penrose_20261017.md) in a different setting: the named packets matter, not merely their total. Here the transfer pins the exact incidence on a specified coset; it does not transfer the October inequality or any of its hypotheses.

## Two-extra defect masks

A triangle is an entry (i,j,k) of a 3×3×3 cube, indexed by 3i+j+9k for 0≤i,j,k<3. A coordinate line is the set of triangles containing a specified edge. With 11 red edges we have six doubled triangles, since each edge lies in three triangles. Under part permutations and independent permutations inside each part, the doubled supports have exactly these orbits.

| Shape | Representative indices | Named supports | Palettes per support | Per-support counts with 0,1,2 deletable reds |
|---|---|---:|---:|---|
| Adjacent parallel lines in a common face | 18,19,20,21,22,23 | 54 | 15 | 1,2,12 |
| Parallel lines with both fixed coordinates different | 9,10,11,21,22,23 | 54 | 10 | 0,0,10 |
| Two skew lines in distinct directions | 9,10,11,18,21,24 | 162 | 11 | 0,2,9 |
| A 2×2 rectangle plus two points on the opposite perpendicular line | 0,9,22,23,25,26 | 81 | 12 | 12,0,0 |

There are **351 named supports** and **4,104 labeled palettes**. Exactly **1,026** of the palettes have no red edge that can be deleted alone while staying legal. The last family contributes **972** of those and contains no full coordinate line. It is an obstruction to an implementation that models simultaneous faults as a union of single-edge anchors. It is not an obstruction to a legal palette on the host.

Deleting a red edge is legal exactly when all three triangles through it are doubled. For the census, first enumerate the 512 edge tables between the first two parts. For each vertex in the third part, independently choose its two three-bit neighbor words and retain them when the nine triangles through that vertex all have one or two reds. Combining the three choices exhausts the labeled palettes without quotienting. Then quotient their actual doubled supports, retaining the number of preimages and deletion counts; the quotient does not determine an edge palette. The script below has no search cutoff.

```js
const R=n=>Array.from({length:n},(_,i)=>i);
const check=(x,m)=>{if(!x)throw Error(m);};
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const pop=x=>x.toString(2).replaceAll("0","").length;
const H=new Map(), hist={}, removable=new Map();
for(let a=0;a<512;a++){
 const choices=[];
 for(let b=0;b<8;b++)for(let c=0;c<8;c++){
  let d=0,ok=true;
  for(let i=0;i<3;i++)for(let j=0;j<3;j++){
   const s=(a>>(3*i+j)&1)+(b>>i&1)+(c>>j&1);
   if(s===0||s===3)ok=false;
   if(s===2)d|=1<<(3*i+j);
  }
  if(ok)choices.push([pop(b)+pop(c),d,b,c]);
 }
 for(const p of choices)for(const q of choices)for(const r of choices){
  const red=pop(a)+p[0]+q[0]+r[0];
  hist[red]=(hist[red]||0)+1;
  if(red!==11)continue;
  const d=p[1]+512*q[1]+262144*r[1];
  check(pop(d)===6,"six doubled triangles");
  H.set(d,(H.get(d)||0)+1);
  const layers=[p,q,r];let count=0;
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)if((a>>(3*i+j)&1)&&layers.every(e=>e[1]>>(3*i+j)&1))count++;
  for(let k=0;k<3;k++){
   const [_,dx,b,c]=layers[k];
   for(let i=0;i<3;i++)if((b>>i&1)&&[0,1,2].every(j=>dx>>(3*i+j)&1))count++;
   for(let j=0;j<3;j++)if((c>>j&1)&&[0,1,2].every(i=>dx>>(3*i+j)&1))count++;
  }
  const f=removable.get(d)||[0,0,0];f[count]++;removable.set(d,f);
 }
}
const maps=[];
for(const ax of perms)for(const A of perms)for(const B of perms)for(const C of perms)
 maps.push(R(27).map(i=>{
  const v=[Math.floor(i/3)%3,i%3,Math.floor(i/9)];
  return 3*A[v[ax[0]]]+B[v[ax[1]]]+9*C[v[ax[2]]];
 }));
const rows=[
 [[18,19,20,21,22,23],54,15],
 [[9,10,11,21,22,23],54,10],
 [[9,10,11,18,21,24],162,11],
 [[0,9,22,23,25,26],81,12],
],seen=new Set();
for(const [ids,n,k] of rows){
 const orbit=new Set(maps.map(p=>ids.reduce((z,i)=>z|1<<p[i],0)));
 check(orbit.size===n,"orbit size");
 for(const d of orbit){check(!seen.has(d)&&H.get(d)===k,"disjoint orbit / fiber");check(removable.get(d).join(",")===removable.get(ids.reduce((z,i)=>z|1<<i,0)).join(","),"removal orbit");seen.add(d);}
}
check(seen.size===H.size&&H.size===351,"all doubled masks");
check(Object.values(hist).join(",")==="21,405,4104,21636,49437,49437,21636,4104,405,21","palette spectrum");
check(rows.map(([ids])=>removable.get(ids.reduce((z,i)=>z|1<<i,0)).join(",")).join(";")==="1,2,12;0,0,10;0,2,9;12,0,0","removable-edge census");
console.log({paletteSpectrum:hist,distinctMasks:H.size,rows:rows.map(([ids,n,k])=>[ids,n,k,removable.get(ids.reduce((z,i)=>z|1<<i,0))])});
```
