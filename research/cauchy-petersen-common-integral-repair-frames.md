# One integer drawing can serve four Petersen planar repairs, but not five

The [old five-label atlas](https://github.com/eliottcassidy2000/math/blob/3060d3a180007136fdd99e6074a9027a79b59a36/05-knowledge/results/planar_shadows_petersen_switching_20261116/README.md) identifies sixty minimum two-edge planar repairs of Petersen. The common-frame question is different: **how many of the sixty can be made plane without moving any vertex?** The sharp answer is **four**, even when every original edge, including both crossing strands, must be straight and have integer length between integer-coordinate endpoints. There is only one crossing-pattern orbit attaining four. A collection in which *every frame attains four* needs exactly **18 frames** to cover the 60 repairs; allowing unsaturated frames gives the bounds 16–18.

## Three-center density, not planarization

Read [Kintali's Hexagon preprint](https://hexagonmath.org/2612.03660v1), §1.3 and §2.1, as a distinction between two tasks. Its large theorem extends an arithmetic plane drawing across a disk, maintaining choices of boundary paths, receivers and angle margins. Here only the three-neighbor placement effect is needed. By [Corvaja–Turchet–Zannier, Theorem 1](https://link.springer.com/article/10.1007/s10711-025-01019-0), points at rational distances from three rational noncollinear centers are dense in the plane. Such a point has rational coordinates: subtract the three squared-distance equations in pairs and solve the resulting two-by-two rational linear system. For two neighbors use their Theorem 4 (or add an auxiliary rational third center).

Consequently, for any 3-degenerate graph any generic straight-line drawing can be perturbed within arbitrarily small fixed neighborhoods to make all coordinates and edge lengths rational, maintaining all strict orientation signs. In reverse degeneracy order, each new vertex pays at most three old neighbors, and avoiding collinear triples is an open condition. One common scaling gives integer coordinates and integer lengths. This pays every edge of Petersen and K₃,₃ without turning any crossing into a junction. It does not independently audit Kintali's full theorem, nor apply by this argument to K₅ with its fourth earlier neighbor. [Weil's separate six-point construction](https://github.com/eliottcassidy2000/math/blob/8152e811f426b4f681c63c773b1ccbd147817429/research/weil-harborth-kuratowski-petersen-integral-crossings.md) handles K₅ directly.

## Exact common-frame bound

Mark the original graph edges as vertices of a crossing graph, joining two whenever their segments cross. The sets of deleted edges that leave a plane drawing are exactly its vertex covers; identity of the crossing strands is retained. We use generic drawings (any simultaneous finite list of plane repairs can be preserved by a generic perturbation for this combinatorial upper bound). Petersen minus one edge is nonplanar: delete a vertex incident to that edge and the old K₃,₃ subdivision remains. Therefore the crossing graph has no one-vertex cover.

If the crossing graph has two disjoint edges, every two-vertex cover must select one endpoint from each, so there are at most four. If it has no two disjoint edges, its nonisolated part is a star or a triangle: the star has a one-vertex cover, and the triangle has just three two-vertex covers. In the saturated four-cover case the crossing graph is exactly two disjoint edges, since any additional edge would destroy at least one of the four covers. The coordinates in the replay attain four; the density argument then pays all fifteen Petersen edges at once. This also proves the optimal two-crossing paid straight-line count independently of bending or planarization. For K₅ and K₃,₃ the same vertex-cover argument caps a common frame at two one-edge repairs; a single-crossing paid drawing attains both.

## Classification and portfolio

Use lexicographic two-subset vertices and lexicographic disjointness edges. Retain the archive's exact criterion: a planar two-edge deletion uses disjoint edges with an endpoint connector. Involutions then have product of order five. The 150 potential patterns of two crossings whose four cuts are all legal fall into three S₅ orbits of sizes 60, 30, 60. Planarize the two proposed crossings, requiring alternating strands at each degree-four vertex. Enumerating cyclic rotations gives two spherical rotations for the first orbit and zero for the other two; Euler characteristic checks the genus. All patterns of the first orbit are straight-line realizable by relabeling the witness. The 60 resulting distinct four-repair blocks act on the 60 planar deletion masks.

The replay supplies 18 relabelings covering all 60 masks and excludes a cover by 17 or fewer *four-repair* frames. The search always chooses an uncovered mask and branches over frames covering it, rejecting a branch only if the remaining slots cannot cover the remaining masks even at four fresh masks per slot, or the same uncovered set already failed with at least as many slots. A general portfolio of 15 would have to use four fresh repairs per frame, so is also impossible; 16–18 is the asserted interval when frames with fewer than four repairs are permitted.

## Archive crosswalk

- [November five-label planar shadows](https://github.com/eliottcassidy2000/math/blob/3060d3a180007136fdd99e6074a9027a79b59a36/05-knowledge/results/planar_shadows_petersen_switching_20261116/README.md) distinguishes the graph's 60 order-five repairs and the K₅/K₃,₃ exits. This note retains the original labels across different repairs.
- [November integer-flow exits](https://github.com/eliottcassidy2000/math/blob/e2d995a66342d88d6bd15a1e2916586cd614891a/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md) keep paths and flows through contractions and suppressions. A paid two-edge path is not automatically a paid segment when straightened. The transfer here pays the original edges directly, not via a rejoined path.
- [December unit-distance repair spaces](https://github.com/eliottcassidy2000/math/blob/5204d5d3d028404ae531f9964fcd2e51e1ca6c04/05-knowledge/results/hardy_kuratowski_seven_edge_realization_spaces_20261212.md) ask for equal lengths; the common frames here permit differing integer lengths.
- [December Pollock ports](https://github.com/eliottcassidy2000/math/blob/6b10eb527571bf9bc60f78306b58aefafeb9258b/05-knowledge/results/petersen_pollock_chanpak_20261208/POLLOCK-PORTS.md) use the same disjoint-pair positions. The common-frame bound applies when a Pollock chart is encoded literally by these Petersen edges. It imposes no ceiling on cubic representations or on what one can do without this planar drawing requirement.

## Exact replay

```js
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const V=pairs(5), E=pairs(10).filter(([i,j])=>V[i].every(x=>!V[j].includes(x)));
const B=pairs(15).filter(([i,j])=>E[i].every(x=>!E[j].includes(x)));
const P=[[127,136],[176,-49],[41,4],[-305,-23],[5,-81],[79,-64],[29,168],[222,384],[59,62],[250,-72]], K33=[[6,4],[10,2],[4,3],[8,10],[8,2],[7,6]];
function crossing(P,E){
 const orient=(i,j,k)=>{const [[a,b],[c,d],[e,f]]=[i,j,k].map(v=>P[v]);return (c-a)*(f-b)-(d-b)*(e-a);};
 for(let [i,j] of pairs(P.length))for(let k=j+1;k<P.length;k++)if(!orient(i,j,k))throw Error("degenerate");
 return pairs(E.length).filter(([i,j])=>{const [a,b]=E[i],[c,d]=E[j];return orient(a,b,c)*orient(a,b,d)<0&&orient(c,d,a)*orient(c,d,b)<0;});
}
const base=crossing(P,E);
if(String(base)!=="1,4,6,10"||String(crossing(K33,Array.from({length:9},(_,i)=>[i/3|0,3+i%3])))!=="0,8")throw Error("drawing");
const norm=(i,j)=>[Math.min(i,j),Math.max(i,j)].join(",");
const name=C=>C.map(([i,j])=>norm(i,j)).sort().join(";");
const crossCuts=C=>C[0].flatMap(i=>C[1].map(j=>norm(i,j))).sort();
const ok=(i,j)=>E[i].some(a=>E[j].some(b=>V[a].every(x=>!V[b].includes(x))))&&E[i].every(x=>!E[j].includes(x));
const perms=s=>s.length?s.flatMap((x,i)=>perms(s.filter((_,j)=>i!==j)).map(y=>[x,...y])):[[]];
const Ps=perms([0,1,2,3,4]);
const maps=Ps.map(p=>{let m=V.map(v=>V.findIndex(w=>v.map(x=>p[x]).every(x=>w.includes(x))));return E.map(v=>E.findIndex(w=>v.map(x=>m[x]).every(x=>w.includes(x))));});
const moves=(C)=>maps.map(m=>C.map(e=>e.map(i=>m[i])));
const unclassified=new Set(pairs(B.length).map(([i,j])=>[B[i],B[j]]).filter(([a,b])=>new Set([...a,...b]).size===4&&a.every(i=>b.every(j=>ok(i,j)))).map(name));
function spherical(C){
 const erased=new Set(C.flat()), G=E.filter((_,i)=>!erased.has(i)), R=Array.from({length:12},()=>[]);
 const op=[];C.forEach((w,i)=>{op[i]=E[w[0]][0];for(const e of w)for(const v of E[e])G.push([v,10+i]);});
 const A=R.map((_,v)=>G.filter(e=>e.includes(v)).map(e=>e.find(x=>x!==v)));
 const opts=A.map((a,i)=>perms(a.slice(1)).map(z=>[a[0],...z]).filter(z=>i<10||E[C[i-10][0]].includes(z[(z.indexOf(op[i-10])+2)%4])&&z[(z.indexOf(op[i-10])+2)%4]!==op[i-10]));
 let count=0;
 function go(i){
   if(i<12){for(let t of opts[i]){R[i]=t;go(i+1);}return;}
   const seen=new Set();let f=0;
   for(let u=0;u<12;u++)for(let v of R[u]){
     if(seen.has(12*u+v))continue;
     f++;let x=u,y=v;
     while(!seen.has(12*x+y)){seen.add(12*x+y);let a=R[y],z=a[(a.indexOf(x)+1)%a.length];x=y;y=z;}
   }
   if(f===G.length-12+2)count++;
 }
 go(0);return count;
}
const certs=[[[0,3],[7,9]],[[0,4],[8,10]],[[0,4],[8,12]]], sizes=[60,30,60], counts=[2,0,0];
for(let i=0;i<3;i++){
 const orbit=new Set(moves(certs[i]).map(name));
 if(orbit.size!==sizes[i]||spherical(certs[i])!==counts[i])throw Error("orbit");
 for(let a of orbit)if(!unclassified.delete(a))throw Error("candidate");
}
if(unclassified.size||!moves(certs[0]).some(c=>name(c)===name(base)))throw Error("classification");
const family=[...new Map(moves(base).map(c=>[crossCuts(c).join(";"),crossCuts(c)])).values()];
const keys=[...new Set(family.flat())].sort();
if(family.length!==60||keys.length!==60)throw Error("mask count");
const cover=[[1,0,2,4,3],[2,1,4,0,3],[2,0,4,1,3],[1,0,3,4,2],[4,0,1,2,3],[2,0,3,1,4],[2,1,3,0,4],[2,0,1,4,3],[4,3,1,0,2],[4,3,2,0,1],[4,0,2,1,3],[3,1,2,0,4],[1,0,4,2,3],[1,0,3,2,4],[2,0,3,4,1],[4,2,1,0,3],[3,0,4,2,1],[3,0,4,1,2]];
const masksFor=p=>crossCuts(base.map(e=>e.map(i=>maps[Ps.findIndex(q=>String(q)===String(p))][i])));
if(new Set(cover.flatMap(masksFor)).size!==60)throw Error("upper bound");
const bit=i=>1n<<BigInt(i), all=(1n<<60n)-1n, U=family.map(f=>f.reduce((s,v)=>s|bit(keys.indexOf(v)),0n));
const watch=keys.map((_,i)=>U.filter(x=>x&bit(i)));
const pop=M=>{let n=0;while(M){M&=M-1n;n++;}return n;}, mem=new Map();
function can(M,r){
 if(!M)return true;
 const n=pop(M);if(n>4*r||(mem.get(M)??-1)>=r)return false;
 let next=null;
 for(let i=0;i<60;i++)if(M&bit(i)){
   const L=watch[i].map(x=>x&M).filter(x=>n-pop(x)<=4*(r-1));
   if(!L.length)return false;
   if(!next||L.length<next.length)next=L;
 }
 next.sort((a,b)=>pop(b)-pop(a));
 for(let b of next)if(can(M^b,r-1))return true;
 mem.set(M,r);return false;
}
if(cover.length!==18||can(all,17))throw Error("optimal saturated portfolio");
```
