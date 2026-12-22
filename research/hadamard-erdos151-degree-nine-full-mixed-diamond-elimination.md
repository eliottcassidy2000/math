# Degree-nine diamond closes in the full mixed-page chart universe

This completes the widened diamond branch, following the site/edge correction in [the normalized surface note](https://github.com/eliottcassidy2000/math/blob/a14b0bed004e12c8a2b093362fa3c00949467654/research/hadamard-erdos151-corrected-high-page-normalized-surface-curvature.md), the physical counterexample to blanket four-star deletion in [Erdős's audit](https://github.com/eliottcassidy2000/math/blob/377cfbccffd5c3400040b8877027101477c5adea/research/erdos151-degree-nine-diamond-broader-collar-octahedral-shadow.md), and the [complete six-star mixed octahedron repair](https://github.com/eliottcassidy2000/math/blob/c66e44163096b784404a6c08b7b5e8351f98a905/research/hadamard-erdos151-mixed-page-octahedron-six-star-universal-repair.md).

**Theorem:** No actual all-four-page diamond can occur in a minimum-order K4-free maximum-degree-nine selector obstruction after the five-page reduction, even with mixed-page induced-high-site charts. One of two different deletion sets is universally reinsertable: the four diamond vertices, or those four plus the two omitted sites of a full double-star cross board.

## Full physical universe

Choose diamond middle uv and nonadjacent tips x,y. At u root its link at v: the two common tips are degree-four sites, and the [complete rooted atlas](https://github.com/eliottcassidy2000/math/blob/1f2afd4aa477ff470de6e7edebd765f6ca326e65/research/hadamard-erdos151-degree-nine-four-page-paired-star-complete-atlas.md) shows there are exactly THREE root types with two degree-four common sites, none with three. In the canonical notation they are B=3 with A=[1,1,14,14], [1,9,14,14], [9,9,14,14]. Do NOT exclude the third C4 high-site type. The middle's exterior link, after removing the diamond, is a star z on common uv ports a,b and the two normal U-ports, plus zero, one, or both edges from its exceptional U-port to a,b. The same structure holds at v with V. The two triples U,V are disjoint by K4-freeness. Both tips have eight named neighbors u,v,U,V. Each tip's adjacent degree-four hubs u,v have disjoint four-neighborhoods; if the tip had no ninth site, its link would be bipartite. The ninth site q must meet >=2 of each of the two bipartition shores or one edge deletion would give bipartite link. As u,v have degree four already and page cap four holds, q meets exactly two U-sites and two V-sites.

The cross graph L between U,V is literally the same at both tips. It is supported on the union of the omitted row and omitted column at EACH tip: otherwise q and its two neighbors form a forbidden triangle in the link. Allow every subset of these cross edges, including ones that produce additional degree-four SITES in the tip link. We deliberately do not reject them based on site degree, chart topology, or an unmarked clique count. Allow even independent frozen signings of the two q-stars if the actual q sites coincide. This is a superset of physical inputs.

## Exact compiler and all branches

In the first pass, assign each middle its proper exterior bipartition: a,b and the two normals uniform, exceptional and z opposite. In a tip give its four q-neighbors a uniform bit, q opposite, and the two omitted ports arbitrary bits. Read the two fixed shared U,V cross edges at each site. For each feasible tuple choose internal side colors and uv's bit to avoid all crossing triangles and both internal faces.

There are 720 ordered omission-pair/cross-board geometries and 3,483 frozen cross signings. Only 56 geometry/sign inputs fail this first restricted step. For these test all 16 frozen q-arm signings at each tip and every feasible tip vector, maintaining the SAME cross signing, still using proper middle bipartitions. There are 14,336 such tests; only 1,488 require the third step.

Now enumerate the **complete** middle exterior banks for all four optional subsets (none, left, right, both), and every frozen coloring of each (16+32+32+64 raw inputs). Project to five named bits, retaining 115 distinct banks. For every one of the 1,488 remaining tip-pair inputs test all 115² pairs of middle banks. Exactly 19,678,800 intersections, of which 6,944 are empty. They lie in only 32 geometry/frozen-cross groups. **In EVERY failure both tips omit precisely the SAME row and column and the cross board consists of all FIVE available edges (the full double star).** No exception. The independent six-star theorem covers all of these, including omitted normal or exceptional ports and both extra middle edges: delete the two omitted sites in addition to the four diamond vertices. That proof requires only proper exterior bipartitions, independently of the outside palette. Thus a minimum obstruction with this physical geometry is impossible, even though four-star surgery can fail.

This proves the theorem without conflating induced high-site and actual high-face links. The broader degree-nine conjecture remains open: normalized triangles, pinch connections and four-page edges in no high face require their own repairs.

## Standalone exhaustive replay

```js
const E=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)E.push([i,j]);
function edge(a,b,m){let q=3;if(a&b)q&=1;if((~(a|b))&m)q&=2;return q;}
function ext(A,B){for(let su=0;su<2;su++)for(let sv=0;sv<2;sv++){
 let U=su?3:4,V=sv?3:4,uv=su===sv?1<<(1-su):3;
 for(let e=0;e<2;e++)if(uv>>e&1){
  let ok=Q=>Q.some(([x,y])=>{let a=edge(U,x,7),b=edge(V,y,7);return a&&b&&!(a===(1<<e)&&b===(1<<e))});
  if(ok(A)&&ok(B))return true;
 }}return false;
}
function restricted(i,j,es,frozen){let z=[];
 for(let s=0;s<2;s++)for(let f=0;f<4;f++){
  let a=(s?7:0)^((f&1)?1<<i:0),b=(s?7:0)^((f&2)?1<<j:0);
  if(es.every(([u,v],k)=>!(((a>>u)&1)===(frozen>>k&1)&&((b>>v)&1)===(frozen>>k&1))))z.push([a,b]);
 }return z;
}
let charts=0,inputs=0,fail0=[];
for(let aa=0;aa<9;aa++)for(let bb=0;bb<9;bb++){
 let ai=Math.floor(aa/3),aj=aa%3,bi=Math.floor(bb/3),bj=bb%3,allowed=0;
 for(let [k,[i,j]] of E.entries())if((i===ai||j===aj)&&(i===bi||j===bj))allowed|=1<<k;
 for(let L=allowed;;L=(L-1)&allowed){charts++;let es=E.filter((_,k)=>L>>k&1);
  for(let frozen=0;frozen<(1<<es.length);frozen++){inputs++;
   if(!ext(restricted(ai,aj,es,frozen),restricted(bi,bj,es,frozen)))fail0.push({aa,bb,L,frozen});
  }if(!L)break;
 }
}
function bank(i,j,es,frozen,qword){let out=[],qe=[];
 for(let v=0;v<3;v++)if(v!==i)qe.push(v);
 for(let v=0;v<3;v++)if(v!==j)qe.push(v+3);
 for(let b=0;b<64;b++){
  if(!es.every(([u,v],k)=>!(((b>>u)&1)===(frozen>>k&1)&&((b>>(v+3))&1)===(frozen>>k&1))))continue;
  for(let q=0;q<2;q++)if(qe.every((v,k)=>!((b>>v&1)===q&&(qword>>k&1)===q))){out.push([b&7,b>>3]);break;}
 }return out;
}
let fail=[],count=0;
for(let {aa,bb,L,frozen} of fail0){let es=E.filter((_,k)=>L>>k&1);
 let A=Array.from({length:16},(_,c)=>bank(Math.floor(aa/3),aa%3,es,frozen,c));
 let B=Array.from({length:16},(_,c)=>bank(Math.floor(bb/3),bb%3,es,frozen,c));
 for(let i=0;i<16;i++)for(let j=0;j<16;j++){count++;
  if(!ext(A[i],B[j]))fail.push({aa,bb,L,frozen,i,j,A:A[i],B:B[j]});
 }
}
let can=new Set();
for(let p=0;p<4;p++){let es=[[0,5],[1,5],[2,5],[3,5]];
 if(p&1)es.push([0,4]);if(p&2)es.push([1,4]);
 for(let c=0;c<1<<es.length;c++){let m=0;
  for(let b=0;b<64;b++)if(es.every(([i,j],k)=>!((b>>i&1)===(c>>k&1)&&(b>>j&1)===(c>>k&1))))m|=1<<(b&31);
  can.add(m>>>0);
 }
}
let cen=[...can],count2=0,pairsFail=0,badGeo=new Set;
for(let item of fail){let good=Array(32).fill(0);
 for(let u=0;u<32;u++)for(let v=0;v<32;v++){
  let uv=edge(u&3,v&3,3),U=u>>2,V=v>>2;
  for(let e=0;e<2;e++)if(uv>>e&1){
   let ok=Q=>Q.some(([x,y])=>{let a=edge(U,x,7),b=edge(V,y,7);return a&&b&&!(a===(1<<e)&&b===(1<<e))});
   if(ok(item.A)&&ok(item.B)){good[u]|=1<<v;break;}
  }
 }
 let n=0;
 for(let i=0;i<cen.length;i++){let m=0;for(let u=0;u<32;u++)if(cen[i]>>u&1)m|=good[u];
  for(let j=0;j<cen.length;j++){count2++;if(!(m&cen[j]))n++;}
 }
 if(n){pairsFail+=n;let {aa,bb,L,frozen}=item;
  if(aa!==bb||L.toString(2).replaceAll("0","").length!==5)throw Error("unhandled geometry");
  badGeo.add([aa,bb,L,frozen].join(","));
 }
}
let result={charts,inputs,fail0:fail0.length,count,fail:fail.length,central:cen.length,count2,pairsFail,groups:badGeo.size};
if(JSON.stringify(result)!=='{"charts":720,"inputs":3483,"fail0":56,"count":14336,"fail":1488,"central":115,"count2":19678800,"pairsFail":6944,"groups":32}')throw Error(JSON.stringify(result));
console.log(result);
```

Archive sources: [July Farey diamond integral lift](https://github.com/eliottcassidy2000/math/commit/cc9bf590ef477528aa568052253b2e7167250f75) suggests preserving the third chart rather than quotienting it away; [October weighted core transport allocation](https://github.com/eliottcassidy2000/math/blob/e6af8a6222eef80f3f4f7cc72782f1885914a367/05-knowledge/results/weighted_core_transport_20261020/allocation.md) motivates a conditional choice of deletion set from the exact physical core; [August four-axis staircase compression](https://github.com/eliottcassidy2000/math/commit/2867a7b760f99dc3e4eb8ba210584f6e76b2fdf3) distinguishes a single shared cross board from two independent projected banks. The complete pairing proof relies on actual graph incidence, not numeral matching.

Note: if a physical diamond shares a pinch tip with another high-face component, the above enumeration already allows that tip's wider induced high-site C4 chart. All external frozen edges and additional high-page classifications are included insofar as they meet those four deleted sites. The six-star exceptional branch likewise uses the actual full rooted atlas of the two added vertices. We do not require the normalized diamond image to be vertex-disjoint from other surface modules.
