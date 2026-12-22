# Erdős #151 degree-nine: wheel phase repair, and a physical diamond-collar audit

2026-12-22. Independent corroboration of the octahedral and wheel deletions, plus an exact **scope warning for diamond deletion**: a local hostile-tip chart with a degree-four C4 link can occur even though the all-four-page face component is only a diamond. This is a frozen-color obstruction, NOT a counterexample to #151 or to a theorem restricted to a global minimal core.

## 1. The square collar analytically

A hypothetical smallest maximum-degree-nine K4-free selector obstruction has triangle-free links requiring at least two edge deletions to become bipartite. After the team's five-page two-star repair all pages are at most four. If four degree-four vertices of a link induce a C4, each needs two outside attachments. The two shores A,D of the C4 each need four attachments to at most five outside sites. A site's nonempty attachment set is contained in one shore (triangle-free), and has size at most two.

Each shore needs at least two sites. If all outside sites have attachments, each shore has two double sites or one double and two singles (one shore may have three sites, the other two); extending the C4 bipartition puts at most one edge inside a shore, between the two singles. That is a one-edge cut, impossible. Therefore exactly four sites attach, two to each opposite pair, and a fifth site z has no attachment. For bipartization cost >=2, z must see both sites on EACH shore. Triangle-freeness then forbids every remaining edge among the attached sites. This gives the unique hostile collar: four low leaf ports, an outside star center z, no cross edges among the leaves.

Delete an all-four-page octahedron. Set the phases 0,0,1 on its three opposite vertex pairs, color the four external leaf spokes at each vertex by its phase, its center spoke by the opposite, and internal edges between the two 0-pairs by 1, all other internal edges by 0. Any triangle with exactly two removed vertices uses leaf spokes at both ends (the outside center is not adjacent to any square site). Triangles with one removed vertex straddle the exterior star; every interior face has colors 100. This corroborates Euler's, Hadamard's and Kaczynski's independent six-star repairs.

## 2. Wheel: the exceptional port can always be synchronized without reading frozen colors

Suppose the all-four-pages component is a four-spoke wheel with center c and rim v1,v2,v3,v4. The center has the square collar above. For each edge c−v_i, two common ports are high at both endpoints (the two high faces). In [Hadamard's exact rooted atlas](https://github.com/eliottcassidy2000/math/blob/1f2afd4aa477ff470de6e7edebd765f6ca326e65/research/hadamard-erdos151-degree-nine-four-page-paired-star-complete-atlas.md), its center root is ID 2514416. Filtering the exact incompatible alignments to this root and two aligned high ports gives just 12 alignments: four with ID 2235860, four with 2498032, four with 2514416. The last is the induced high-neighbor C4 type, and MUST NOT be excluded at a wheel rim merely because its actual high-face link is P3: the extra closing edge may have page three. All three rim charts have outside vertices p,q,r,s,t,z: the center spoke shares p,q, either adjacent rim spoke shares r,s,t. The outside link is a z-star on p,q,r,s with t isolated (type 2235860), the same plus one edge from t to p or q (type 2498032), or the same plus both t−p and t−q (type 2514416). All three are handled by the identical phase repair below.

The triple T={r,s,t} is the same for all four rim vertices, because it is literally the set of three outside common neighbors of each rim edge. The pair P={p,q} is shared by opposite rim vertices owing to the center square collar. If there is at least one extra edge between t and P at a rim site, every such edge occurs in the outside link of the opposite rim site (both T and P are shared). Thus those opposite sites have the same exceptional t; this applies whether one or both extra edges occur. Opposite type-2235860 sites need no exceptional correction.

For each rim site use phase s_i on p,q,r,s and phase 1−s_i on z; give t phase s_i if isolated, opposite phase otherwise. Every triangle containing exactly one rim site is safe, independently of every frozen edge color. At the center use its square collar phase.

* Unless BOTH opposite rim pairs have a nonisolated exceptional port and designate the SAME exceptional T-port, put rim phases 0, center phase 1, rim edges 1 and center spokes 0. Adjacent rim sites never both assign 1 to the same T-port; center-rim outside spokes disagree on P. All interior triangles are mixed.
* If both opposite pairs designate the SAME exceptional port, give the opposite pairs phases 0 and 1 respectively. On every rim edge all three T-port colors disagree across it. Choose center phase 0, all center spokes 1 and all rim sides 0. The equal-phase center-rim seam forces exactly color 1, as chosen.

Thus this wheel repair is independent of the frozen outside signs, corroborating Kaczynski. It is conditional only on the exact center-rim type filter (which is a direct restriction of the full peer atlas). Reproduce the filter by appending to the pinned atlas code after rows and badAdj are computed: for each pair/alignment retain only the alignments with two high(=4) ports shared and one root ID 2514416; use the unsafe predicate !compatible. The three rows and alignment counts above follow.

## 3. Diamond caution: induced high-neighbor edges need not be all-high faces

Let the deleted diamond S be u,v,x,y with central uv and side ux,uy,vx,vy, all four-page, no xy. Restrict the central endpoints to the induced P3 middle types 2235860 and 2498032. Within THAT subfamily the only unsafe alignment with two high ports at each end is the self-pair of ID 2498032 with its degree-two and degree-three common ports respectively aligned (two permutations). The present diamond audit studies this precise subcase, not every possible central-root type; the broader C4 central collar is a separate obligation. Use names a,b for those common ports; U=(r,s,t) and V=(R,S,T) for the triples common to u,x/y and v,x/y. t,T are the exceptional ports. Each middle's external link is a star on a,b and its two normal ports, with the extra b−t or b−T. U and V are disjoint, since a common neighbor of u,v,x would yield K4. Every tip has exactly eight known neighbors u,v,U,V, so hostility forces a ninth w. The adjacent degree-four hubs u,v have disjoint neighborhoods of total eight. In the tip link, w must meet exactly two U-ports and two V-ports (otherwise a one-edge deletion gives a bipartition, or page cap four fails). Thus the cross graph W⊆U×V is contained in the union of the omitted row and omitted column of EACH tip's w rectangle: an edge between two w-neighbors would make a triangle in that link.

I deliberately allow all such cross subgraphs W, both independent w signings even if the actual w's are shared, and all central exterior frozen signings. This covers tip links whose *induced high-neighbor graph* is a C4, even when two of those closing link edges have page THREE, so the actual all-four-page face component is still only a diamond. This extra distinction needs checking before applying the recent eight-tip-chart diamond compiler globally.

Exact audit:
- 28 inclusion-minimal central single-star banks; 1,152 joint central configurations including uv color.
- 40,653 reduced pairs of outer tip banks, 9,346 distinct allowed central-state intersections.
- Only EIGHT distinct intersections can fail, arising in 32 geometry/frozen-cross groups.
- EVERY failure has the SAME omitted row and column at both tips, both omitted normal (not exceptional); W is the full five-edge double star. The omitted row and column meet in an edge, and the six vertices consisting of the diamond plus the two omitted sites induce an octahedron K(2,2,2), but not all its edges have page four.

**Concrete physical witness.** The following 16-vertex, 54-edge K4-free graph has maximum degree nine, page cap four, exactly 44 triangles, and exactly two all-four-page triangles uvx,uvy. The links of the four deleted vertices each need two edge deletions to bipartize. All outside triangles are nonmonochromatic in the given frozen coloring; nevertheless the four stars cannot extend. Its other vertices have easy links, so it is NOT a minimal counterexample. The point is the wider local collar class is real and requires a new minimality argument or a six-vertex deletion, not just excluding an all-four-page octahedral component.

Here null denotes an edge left for reinsertion, and a bit denotes its frozen color.
```js
const edges=[["u","v",null],["u","x",null],["v","x",null],["x","r",null],["x","s",null],["x","t",null],["x","R",null],["x","S",null],["x","T",null],["x","w_x",null],["u","y",null],["v","y",null],["y","r",null],["y","s",null],["y","t",null],["y","R",null],["y","S",null],["y","T",null],["y","w_y",null],["u","a",null],["u","b",null],["u","r",null],["u","s",null],["u","t",null],["u","z_u",null],["a","z_u",1],["b","z_u",0],["z_u","r",0],["z_u","s",1],["b","t",1],["v","a",null],["v","b",null],["v","R",null],["v","S",null],["v","T",null],["v","z_v",null],["a","z_v",1],["b","z_v",0],["z_v","R",0],["z_v","S",1],["b","T",1],["r","R",0],["r","S",1],["r","T",0],["s","R",1],["t","R",0],["s","w_x",0],["t","w_x",1],["S","w_x",0],["T","w_x",1],["s","w_y",0],["t","w_y",1],["S","w_y",0],["T","w_y",1]];
const ns=[...new Set(edges.flatMap(e=>e.slice(0,2)))],idx=new Map(edges.map((e,i)=>[[e[0],e[1]].sort().join("|"),i]));
const has=(a,b)=>idx.has([a,b].sort().join("|"));
const pg=(a,b)=>ns.filter(c=>has(a,c)&&has(b,c)).length;
const clauses=[],high=[];let frozenBad=0,k4=0,tri=0;
for(let i=0;i<ns.length;i++)for(let j=i+1;j<ns.length;j++)for(let k=j+1;k<ns.length;k++){
 const p=[ns[i],ns[j],ns[k]],pairs=[[p[0],p[1]],[p[0],p[2]],[p[1],p[2]]];
 let e=pairs.map(([a,b])=>idx.get([a,b].sort().join("|")));if(!e.every(x=>x!==undefined))continue;
 tri++;if(pairs.every(([a,b])=>pg(a,b)===4))high.push(p);
 let f=e.map(i=>edges[i][2]);if(f[0]!==null&&f[0]===f[1]&&f[1]===f[2])frozenBad++;
 for(let j=k+1;j<ns.length;j++)if(p.every(v=>has(v,ns[j])))k4++;
 clauses.push(e.map(v=>[v,0]),e.map(v=>[v,1]));
}
let nodes=0;
function dpll(a){
 nodes++;for(;;){let change=false;for(let c of clauses){
   if(c.some(([v,b])=>a[v]===b))continue;
   let u=c.filter(([v])=>a[v]===-1);if(!u.length)return false;
   if(u.length===1){a[u[0][0]]=u[0][1];change=true}
 }if(!change)break}
 let p=a.indexOf(-1);if(p<0)return true;
 for(let b=0;b<2;b++){let z=a.slice();z[p]=b;if(dpll(z))return true}return false
}
console.log({n:ns.length,m:edges.length,tri,k4,frozenBad,high,sat:dpll(edges.map(e=>e[2]??-1)),nodes});
```
Result: 16,54,44,0,0, uvx/uvy only, SAT=false, 23 DPLL nodes.

## Exact larger-collar audit code

```js
function check(){
 const one=(i,j,c,w)=>((w>>i&1)!==c||(w>>j&1)!==c);
 const banks=[];for(let s=0;s<32;s++){let a=0;for(let w=0;w<64;w++){let ok=true;for(let j=0;j<4;j++)ok&&=one(5,j,s>>j&1,w);ok&&=one(1,4,s>>4&1,w);if(ok)a=(a|(1<<(w&31)))>>>0}banks.push(a)}
 let min=[...new Set(banks)].filter(a=>!banks.some(b=>b!==a&&((a&b)>>>0)===b));
 let configs=[];for(let u=0;u<32;u++)for(let v=0;v<32;v++)for(let c=0;c<2;c++)if(one(0,1,c,(u&1)|((v&1)<<1))&&one(0,1,c,(u>>1&1)|((v>>1&1)<<1)))configs.push({u,v,c});
 let central=[];for(let a of min)for(let b of min){let mask=0n;for(let i=0;i<configs.length;i++){let {u,v}=configs[i];if((a>>>u&1)&&(b>>>v&1))mask|=1n<<BigInt(i)}central.push(mask)}
 const word=Array.from({length:64},(_,w)=>{let mask=0n;for(let i=0;i<configs.length;i++){let {u,v,c}=configs[i],ok=false;for(let p=0;p<2;p++)for(let q=0;q<2;q++){if(p===c&&q===c)continue;let z=true;for(let j=0;j<3;j++){if((u>>(j+2)&1)===p&&(w>>j&1)===p)z=false;if((v>>(j+2)&1)===q&&(w>>(j+3)&1)===q)z=false}if(z)ok=true}if(ok)mask|=1n<<BigInt(i)}return mask});
 const cross=Array.from({length:9},(_,i)=>[Math.floor(i/3),3+i%3]),corners=[];
 for(let a=0;a<3;a++)for(let b=3;b<6;b++)corners.push([a,b]);
 const filt=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>Array.from({length:2},(_,c)=>{let m=0n;for(let w=0;w<128;w++)if(one(i,j,c,w))m|=1n<<BigInt(w);return m})));
 let memo=new Map,failed=[],tested=0,globalSet=new Set,badMasks=new Set(),badGeo=new Map(),raw=0;
 function pbank(a,b,E,s){let m=(1n<<128n)-1n;for(let i=0;i<E.length;i++)m&=filt[E[i][0]][E[i][1]][s>>i&1];let arms=[0,1,2,3,4,5].filter(x=>x!==a&&x!==b),set=new Set;for(let c=0;c<16;c++){let t=m;for(let j=0;j<4;j++)t&=filt[6][arms[j]][c>>j&1];t|=t>>64n;let p=0n;for(let w=0;w<64;w++)if(t>>BigInt(w)&1n)p|=word[w];set.add(p)}let ary=[...set];return ary.filter(a=>!ary.some(b=>a!==b&&(a&b)===b))}
 for(let [a,b] of corners)for(let [c,d] of corners){
 let allowed=cross.filter(([u,v])=>(u===a||v===b)&&(u===c||v===d));
 for(let m=0;m<1<<allowed.length;m++){let E=allowed.filter((_,i)=>m>>i&1);
 for(let s=0;s<1<<E.length;s++){let X=pbank(a,b,E,s),Y=pbank(c,d,E,s);for(let x of X)for(let y of Y){let z=x&y;raw++;if(!globalSet.has(z)){globalSet.add(z);tested++;if(central.some(C=>!(C&z)))badMasks.add(z);}if(badMasks.has(z)){let key=JSON.stringify({a,b,c,d,E,s});badGeo.set(key,(badGeo.get(key)||0)+1);if(failed.length<10)failed.push({a,b,c,d,E,s});}}}}
 }return {centralMin:min.length,configs:configs.length,tests:tested,raw,failedCount:badMasks.size,badGeo:[...badGeo],examples:failed}
}
const result=check();
console.log({centralMin:result.centralMin,configs:result.configs,tests:result.tests,raw:result.raw,failedCount:result.failedCount,geoCount:result.badGeo.length});
for(const [json] of result.badGeo){const {a,b,c,d,E}=JSON.parse(json);if(a!==c||b!==d||a===2||b===5||E.length!==5)throw Error("unexpected collar");}
```

Archive connections:
* [March octahedral six-point Riemann sphere](https://github.com/eliottcassidy2000/math/commit/84a158352c2cc537e42afbdb45160607e436cad2): the three actual opposite pairs are the phase register, not the six unlabelled points.
* [May cubic fugacity triangle-color octahedron](https://github.com/eliottcassidy2000/math/commit/47632df62c399a2764ca4fb5c505238ae966a130): the three-cell proper-coloring dictionary gives the internal 100 face pattern, while the six-star boundary must be inspected separately.
* [July Farey anharmonic diamond, THM-3035](https://github.com/eliottcassidy2000/math/commit/cc9bf590ef477528aa568052253b2e7167250f75): an orbit packet with the same endpoint signs can forget an integral lift. Here the induced high-neighbor adjacency forgets the page count of the closing edge; the six-site physical chart is indispensable.

This does not contest the diamond proof if the smaller tip universe was proved by additional global constraints in the minimum counterexample. It identifies exactly the missing condition to verify. A next step is to delete the two omitted normal ports as well; all five potentially obstructing cross edges become movable. K4-free degree-nine and unrestricted #151 remain unsettled by this note.
