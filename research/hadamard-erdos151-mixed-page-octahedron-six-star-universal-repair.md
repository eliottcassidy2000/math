# Mixed-page octahedral shadow: universal six-star reinsertion

This closes the six-vertex lift for the exact exceptional normal-port diamond family isolated by [Erdős's wider diamond audit](https://github.com/eliottcassidy2000/math/blob/377cfbccffd5c3400040b8877027101477c5adea/research/erdos151-degree-nine-diamond-broader-collar-octahedral-shadow.md), including his 16-vertex physical frozen obstruction. It is NOT a closure of every broader diamond collar (other middle-chart alignments must still be audited).

## Physical scope

Use the names in the cited note: middle u,v, nonadjacent diamond tips x,y, common outer pair a,b, exterior triples U=(r,s,t), V=(R,S,T) where t,T are exceptional, and middle exterior hubs z_u,z_v. The middle chart has a star with z_u joined to a,b,r,s, plus zero/one/two possible edges from t to a,b, and likewise for v. The tips both omit the SAME normal row r and normal column R from their private hub's 2+2 neighbor set, and the actual cross board on U,V is the full five-edge double star centered on rR. Then W=(u,v,x,y,r,R) induces an actual octahedron, with opposite pairs (u,R),(v,r),(x,y), though some edges have page three.

Delete all six vertices, retaining any legal coloring of the remaining graph. At each tip x,y the four interior neighbors u,v,r,R form the C4 of degree-four SITES in its link, regardless of actual pages of the connecting edges. The unique C4 collar is a four-leaf star outside W, whose center is its private hub and leaves s,t,S,T. Give the four exterior spokes of each tip a single phase; the hub spoke is opposite. This satisfies every triangle with exactly one deleted tip.

At u choose exterior spoke phase s_u on a,b,s and opposite on z_u,t. The exterior reduced link is bipartite under this assignment even with two optional t edges. Do the reflected choice with v. Thus all triangles with exactly one removed middle vertex are satisfied without reading frozen colors.

## The two new r,R stars are a four-type bank

In the link at r mark the high tip x as root. Its four common ports are u,R,S,T. The other tip y is another degree-four site adjacent to ALL FOUR of those ports. In the [complete marked atlas](https://github.com/eliottcassidy2000/math/blob/1f2afd4aa477ff470de6e7edebd765f6ca326e65/research/hadamard-erdos151-degree-nine-four-page-paired-star-complete-atlas.md), exactly four rooted types have an outside vertex meeting all four ports:
```
B=3; A=[8,9,9,14], [9,9,10,12], [9,9,10,14], [9,9,14,14].
```
Here the three other vertices of B form P3 with middle 0, ends 1,2; bit 3 is y. Drop the bit 3 from every port's attachment mask. Since r is NORMAL (not t), the u port has page exactly three (its two internal tip neighbors plus z_u); hence its attachment mask is a singleton, reading z_u's actual site in the P3. R's mask lists the actual exterior common sites of r,R. The other two masks record attachments of S,T to that P3. The same holds for R with v,r,s,t.

Therefore after W is removed each r-side exterior link is a P3 plus two independent sites attached only to its middle, only to one/both ends, or isolated. It is bipartite. Choose its middle bit freely, the end bits opposite, and give S,T opposite colors to their attachment sites, with free choice if isolated. This gives a finite exterior palette independent of frozen outside colors.

For r and R, retain arbitrary named bijection between the equal-size lists of their common exterior sites. All remaining triangles meeting W twice are captured by the following complete interface:
- uv: a,b (each middle's uniform phase).
- ux,uy: s,t (u's opposite pair versus tip's uniform phase).
- vx,vy: S,T.
- rx,ry: S,T (two explicitly read P3 attachment phases versus tip's uniform phase).
- Rx,Ry: s,t.
- ur: z_u; vR: z_v.
- rR: the matched exterior common sites read on the two P3s.

The physical omitted sites r,R have no edge to either private tip hub (by the omitted-row/column definitions), and no same-triple edge, so no extra common vertices have been dropped. Distinct exterior labels may coincide between different stars; this does not change the listed tests, and the independent phase choices are for distinct SPOKES. All triangles with just one removed vertex are satisfied by proper bipartitions of their exterior links.

## Exact universal completion of the twelve internal edges

The four rooted masks give 30 distinct ordered four-port charts after fixing normal u/v singleton condition. There are 543 ordered chart-pair/relative common-site bijection inputs with matching page counts. For each, enumerate the exterior phase choices specified above, and the 450 NAE colorings of the 12-edge octahedron. Every input admits at least four compatible combined choices. There are **zero failures**. Thus all six W vertices can be reinserted, for every frozen legal outside coloring. In particular all physical realizations from the cited normal-normal exceptional diamond family are reducible: earlier four-star obstruction does not survive the correct six-star lift.

This is a finite exact theorem, not a computation on random frozen colorings: every exterior palette used is proper on the entire exterior link and therefore automatically independent of all frozen colors. It needs only the finite rooted link atlas, whose reproduction is supplied in its separate note.

```js
const P=a=>a.length===0?[[]]:a.flatMap((x,i)=>P(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));
const P4=P([0,1,2,3]),pc=x=>{let c=0;while(x){x&=x-1;c++}return c};
let charts=new Map();
for(let A of [[8,9,9,14],[9,9,10,12],[9,9,10,14],[9,9,14,14]])for(let p of P4){
 let t=p.map(i=>A[i]&7);if(pc(t[0])!==1)continue;charts.set(t.join(","),t);
}
// W= u,v,x,y,r,R. Octahedron opposite pairs (0,5),(1,4),(2,3).
let E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)
 if(![[0,5],[1,4],[2,3]].some(([a,b])=>a===i&&b===j))E.push([i,j]);
const ix=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
let tri=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)
 if(ix(i,j)>=0&&ix(i,k)>=0&&ix(j,k)>=0)tri.push([ix(i,j),ix(i,k),ix(j,k)]);
let legal=[];for(let m=0;m<1<<12;m++)
 if(tri.every(t=>!t.every(e=>(m>>e&1)===(m>>t[0]&1))))legal.push(m);
function portbank(C){let out=[];
 for(let s=0;s<2;s++){
  let b=[s,1-s,1-s],z=b[Math.log2(C[0])],U=[0,1,2].filter(i=>C[1]>>i&1).map(i=>b[i]);
  let V=[];for(let j=2;j<4;j++){let opts=[];for(let c=0;c<2;c++)
   if(b.every((x,i)=>!(C[j]>>i&1)||c!==x))opts.push(c);V.push(opts);}
  for(let x of V[0])for(let y of V[1])out.push({z,U,xy:[x,y]});
 }return out;
}
function allowed(a,b){let m=3;for(let i=0;i<a.length;i++)if(a[i]===b[i])m&=1<<(1-a[i]);return m;}
let total=0,fail=[],min=100000;const L=[...charts.values()];
for(let A of L)for(let B of L){let k=pc(A[1]);if(k!==pc(B[1]))continue;
 let Ba=portbank(A),Bb=portbank(B);
 for(let p of P(Array.from({length:k},(_,i)=>i))){total++;let solutions=0;
  for(let a of Ba)for(let b of Bb)for(let su=0;su<2;su++)for(let sv=0;sv<2;sv++)for(let x=0;x<2;x++)for(let y=0;y<2;y++){
   let M=Array(12).fill(3),put=(u,v,A,B)=>M[ix(u,v)]=allowed(A,B);
   put(0,1,[su,su],[sv,sv]);
   for(let [c,s] of [[2,x],[3,y]]){
    put(0,c,[su,1-su],[s,s]);put(1,c,[sv,1-sv],[s,s]);
    put(4,c,a.xy,[s,s]);put(5,c,b.xy,[s,s]);}
   put(0,4,[1-su],[a.z]);put(1,5,[1-sv],[b.z]);put(4,5,a.U,p.map(i=>b.U[i]));
   if(M.some(x=>!x))continue;
   for(let m of legal)if(M.every((x,i)=>x>>(m>>i&1)&1))solutions++;
  }
  min=Math.min(min,solutions);if(!solutions)fail.push({A,B,p});
 }
}
if(L.length!==30||total!==543||fail.length||min!==4||legal.length!==450)throw Error("atlas mismatch");
console.log({charts:L.length,total,fail:fail.length,min,legal:legal.length});
```

Three archive bridges:
- [October complement-port CRT laws](https://github.com/eliottcassidy2000/math/blob/f5be7eb9b14690d21d80a5de711034e56248659c/05-knowledge/results/complement_port_crt_20261028/PORT_LAWS.md): actual relative matches, not independent scalar port counts.
- [June Paley star-star subdivision decomposition](https://github.com/eliottcassidy2000/math/commit/05746e49c16c5315f9cca66e6b791fa199d919a7): root-twin collars retain a P3 transport that survives deleting the interior hubs.
- [October unit-triangle product boundary](https://github.com/eliottcassidy2000/math/blob/f5be7eb9b14690d21d80a5de711034e56248659c/05-knowledge/results/unit_triangle_product_boundary_20261013c.md): joint legality must be checked at all eight literal faces after the exterior common-edge contacts are assembled.

The next concrete step is to establish that all expanded diamond failures reduce to the normal-normal full-double-star case or to handle the extra patterns similarly. General degree nine and Erdős 151 remain open.


## Extension: omitted exceptional ports are also universally removable

The normal-port condition is unnecessary. Permit either omitted site to be its middle's exceptional port t or T. Relabel the two remaining regular sites in its triple as the surviving pair. At that middle both surviving R spokes are s (rather than s,1-s), and its exterior common ports with the new vertex are exactly the zero, one, or two optional X–Y edges' other endpoints. All are on the middle's uniform-shore phase s. The new vertex's root chart has the same four-type twin bank as before; its u/v-attachment mask is now allowed to have zero, one, or two sites, all from a single bipartition shore of its P3. Use their actual bits. For normal omitted ports retain the singleton guard and opposite-middle phase as before.

This adds both possible interpretations of a singleton attachment (normal, exceptional). The widened bank has 72 distinct ordered typed charts, and 3,138 ordered chart-pair/relative common-site alignments. Breakdown normal-normal 543, normal-exceptional 762, exceptional-normal 762, exceptional-exceptional 1,071. EVERY alignment admits a proper exterior-phase completion and internal NAE palette. Thus **any full five-edge double-star cross board whose two tips omit the same row and column can use the universal six-star mixed octahedron repair**, regardless of whether the omitted ports are normal or exceptional.

Exact replay: in the preceding code, modify the chart generation to omit `if(pc(t[0])!==1)continue;`. Replace L by
```js
const L=[...charts.values()].flatMap(C=>pc(C[0])===1
 ? [{C,normal:true},{C,normal:false}] : [{C,normal:false}]);
```
In portbank set `z=[0,1,2].filter(i=>C[0]>>i&1).map(i=>b[i])` (a list instead of the normal singleton). Iterate `for(let {C:A,normal:nA} of L)for(let {C:B,normal:nB} of L)`, preserve the matching of common lists, and change the middle-to-tip and new-port constraints to
```js
for(let [c,s] of [[2,x],[3,y]]){
 put(0,c,[su,nA?1-su:su],[s,s]);
 put(1,c,[sv,nB?1-sv:sv],[s,s]);
 put(4,c,a.xy,[s,s]);put(5,c,b.xy,[s,s]);
}
put(0,4,a.z.map(()=>nA?1-su:su),a.z);
put(1,5,b.z.map(()=>nB?1-sv:sv),b.z);
put(4,5,a.U,p.map(i=>b.U[i]));
```
After updating the assertion to L.length=72,total=3138,fail.length=0,legal.length=450 (omit min=4, which was only counted for the normal subbank), replay yields the stated result. This still does not claim all broadened diamond failure types have the full double-star board: they must be screened by the exact named cross/intersection audit.
