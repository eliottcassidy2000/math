# Two-page odd rails with exact three-edge exterior repair

The [guarded two-edge distance](https://github.com/eliottcassidy2000/math/commit/a5bb7d445a52284f05e3657bf62048bb9ce2e738) can be increased using [Parmenides's six-cycle two-page host](https://github.com/eliottcassidy2000/abstract-structures/blob/9eaad384e1473ead817e357408b72fe158b3c217/frontier/erdos151-sharp-degree-eight-frozen-rail-obstruction.md). Construct a K4-free graph with maximum degree9/page4, a legal frozen exterior having no extension, and least Hamming distance **three** to any exterior coloring admitting extension. This is a lower bound on actual exterior repair cost, NOT unrestricted #151 disproof.

## Uniform orientation and component intersections

Take odd n>=5. Centers c_i on a cycle share two external sites A_i,B_i per rail, and have private p_i,q_i. The exterior link order is
 A_(i−1), p_i, A_i, B_(i−1), q_i, B_i
cyclically. In the exterior graph color shores 0={A_i,q_i}, 1={B_i,p_i}. Orient every link cycle in its displayed order and freeze each exterior edge to the color of its head. Each exterior edge belongs to only one such link. All links are strongly oriented, so every legal spoke word has only the two complementary proper phases. Both rails see the same opposite pair; an odd ring cannot alternate the phases. This is Parmenides's original obstruction with uniform orientation.

The exterior color-zero components are four-vertex paths with vertex sets
 C_i={A_i,p_i,B_(i+1),q_(i+2)}.
Color-one components are four-vertex paths with sets
 D_i={A_i,B_(i−1),p_(i+1),q_(i−1)}.
These formulas follow directly from the six-cycle edges. Each old exterior vertex belongs to one of each path. C_i and D_j can meet only at j=i,i−1,i+2,i+3, each in one different named vertex. These are distinct mod n≥5. Each component has two sites in each proper exterior shore.

## Two guard layers
1. Add an independent first guard for each of these monochrom paths; connect to all four vertices, with color opposite its path. Every old exterior edge has exactly one triangle with a guard and is its minority. Every old vertex v meets two first guards g0,g1, whose spoke colors are 1,0 respectively.
2. Add edge g0g1 at every old v, with color 1−part(v), where part(v) is its proper exterior shore. Each pair of guards meets at most one old v, so these are distinct edges. They form a bipartite first-guard graph. At v, call its incident guard with path color part(v) the residual guard; the other guard spoke is now a minority in triangle v,g0,g1.
3. At each first guard of color c, choose its two old sites in shore c. Add one second guard adjacent to that first guard and those two sites, all three new edges of color c. The two selected old sites are independent; each residual spoke is the minority of its second-guard triangle.

Every old edge and every first guard spoke is now a frozen minority of some actual exterior triangle. The freeze is legal. No K4: old host K4-free, first guard neighbor old sets are paths, first-guard cross edges have at most one common old neighbor, first guard graph bipartite, second guard neighbors span only a two-edge path, and second guards independent. Every old vertex gains three incidences (two first guards and one second). Shared vertices start degree6, private degree3. A first guard has four old neighbors, four distinct opposite first guard neighbors, and one second guard, degree9. Second guards degree3. The center degrees remain8. The page cap is four (each first spoke participates in its path's one or two old-edge triangles and its one cross triangle, plus at most one second-guard triangle). Thus for n odd≥5, V=9n,E=31n,T=22n. n=5 gives 45 vertices,155 edges,110 triangles.

## Exact minimum and multiplicity

To repair an odd rail at least one of the old exterior edges must change. To keep its first guard triangle legal, at least one of its two first guard spokes must also change. That spoke is the minority in another exterior triangle not containing the changed old edge, requiring a third change. This proves ≥3, including arbitrary simultaneous recolorings.

Take any old edge e of color c. It has one endpoint in each proper shore. Its first guard g_c therefore has one residual companion spoke (at shore c) and one nonresidual. Choose either:
- residual spoke: flip either majority edge of its second-guard triangle. Both are legal single-edge flips; a shared second-guard center edge is majority in its two triangles. Then flip the first guard spoke and finally e.
- nonresidual spoke: flip its first-guard cross edge (majority in a single triangle), then the chosen first spoke, then e.

These intermediate exterior palettes are all legal. Flipping old e reverses exactly one link-cycle implication. Its resulting directed path allows a constant real port word; the other centers may use the original complementary proper words and propagate along the cut cycle. (Two independent common pages cannot obstruct both complementary phases.) Thus every such length-three sequence gives an extendable exterior. For the residual companion there are two choices of second-layer edge. For the nonresidual companion the only choice in a size-three repair is the cross edge: choosing the other first spoke instead would leave its own second-guard triangle violated. No other size-three repair is possible, since an old edge and a first spoke and its blocker must all be addressed. Hence exactly 3 per old edge, i.e. **18n** minimal exterior masks. This also gives a legal single-edge schedule in exterior palette space.

The local six-cycle transfer counts 8,8,10,8,8,10 for the six possible link-edge reversals, summing over the two opposite phases on its adjacent original centers, before multiplying by the 2^(n−2) internal path rail choices. Consequently there are 3n(4·8+2·10)2^(n−2)=156n2^(n−2) full minimal repaired palettes; at n=5, 6240. This counts named actual palettes, not maps up to symmetry.

## Replay

The following constructor was executed at odd n=5,7,9,11,13,15. It checks physical triangles, legal exterior coloring, page degrees, minority guards, and all minimum closures.
```js
function guard3(n){const key=(a,b)=>a<b?a+","+b:b+","+a, E=new Map(), id=(i,j)=>n+4*((i+n)%n)+j,part=v=>[0,3].includes((v-n)%4)?0:1;let add=(a,b,type,col)=>{let k=key(a,b);if(E.has(k))throw Error("duplicate");E.set(k,{a,b,type,col});};
for(let i=0;i<n;i++){add(i,(i+1)%n,"rail",null);let cy=[id(i-1,0),id(i,2),id(i,0),id(i-1,1),id(i,3),id(i,1)];for(let j=0;j<6;j++){add(i,cy[j],"spoke",null);add(cy[j],cy[(j+1)%6],"old",part(cy[(j+1)%6]));}}
const old=[...E.values()].filter(e=>e.type==="old"),comp=[new Map(),new Map()],groups=[];let next=5*n;
for(let c=0;c<2;c++){let adj=Array.from({length:5*n},()=>[]);for(let e of old)if(e.col===c){adj[e.a].push(e.b);adj[e.b].push(e.a);}let seen=new Set();for(let v=n;v<5*n;v++)if(!seen.has(v)){let q=[v];seen.add(v);for(let j=0;j<q.length;j++)for(let w of adj[q[j]])if(!seen.has(w)){seen.add(w);q.push(w);}if(q.length!==4)throw Error("component");let g=next++;groups.push([g,c,q]);for(let w of q){comp[c].set(w,g);add(g,w,"first",1-c);}}}
for(let v=n;v<5*n;v++){let g0=comp[0].get(v),g1=comp[1].get(v);add(g0,g1,"cross",1-part(v));}
for(let [g,c,q] of groups){let a=next++;let selected=q.filter(v=>part(v)===c);if(selected.length!==2||E.has(key(...selected)))throw Error("independent");for(let v of [g,...selected])add(a,v,"aux",c);}
let adj=Array.from({length:next},()=>new Set());for(let e of E.values()){adj[e.a].add(e.b);adj[e.b].add(e.a);}let T=[],K4=0,mono=0,pages=new Map(),blocking=new Map();for(let a=0;a<next;a++)for(let b of adj[a])if(a<b)for(let c of adj[a])if(b<c&&adj[b].has(c)){let es=[key(a,b),key(a,c),key(b,c)];T.push(es);for(let k of es)pages.set(k,(pages.get(k)??0)+1);for(let d of adj[a])if(c<d&&adj[b].has(d)&&adj[c].has(d))K4++;if(a>=n){let bits=es.map(k=>E.get(k).col);if(bits.every(x=>x===bits[0]))mono++;for(let i=0;i<3;i++)if(bits[i]!==bits[(i+1)%3]&&bits[i]!==bits[(i+2)%3]){let k=es[i];if(!blocking.has(k))blocking.set(k,[]);blocking.get(k).push(es);}}}
let counts={old:0,first:0};for(let [k,e] of E)if(e.type==="old"||e.type==="first"){if(!blocking.has(k))throw Error("unblocked");counts[e.type]++;}
let closures=0;for(let [k,e] of E)if(e.type==="old"){for(let tri of blocking.get(k))for(let h of tri)if(h!==k){for(let B of blocking.get(h)||[])for(let j of B)if(j!==h){let S=new Set([k,h,j]);let legal=T.every(es=>es.some(z=>E.get(z).col===null)||!es.map(z=>E.get(z).col^+S.has(z)).every((x,i,a)=>x===a[0]));if(legal)closures++;}}}
return {n,V:next,E:E.size,T:T.length,maxDeg:Math.max(...adj.map(a=>a.size)),maxPage:Math.max(...pages.values()),K4,mono,counts,closures};}
for(const n of [5,7,9,11,13,15]){
 const F=guard3(n);
 if(F.V!==9*n||F.E!==31*n||F.T!==22*n||F.K4||F.mono||F.maxDeg!==9||F.maxPage!==4||F.closures!==18*n)throw Error("fixture");
}
const L=[[0,1],[1,2],[2,3],[3,4],[4,5],[5,0]],base=[0,1,0,1,0,1];
const R=(x,y)=>[0,1].filter(c=>![0,1].some(i=>((x>>i)&1)===c&&((y>>i)&1)===c)).length;
let counts=[];
for(let j=0;j<6;j++){
 const freeze=L.map(([i,k],e)=>base[k]^+(e===j));let count=0;
 for(let x=0;x<64;x++)if(L.every(([a,b],e)=>!(((x>>a&1)===(x>>b&1))&&(x>>a&1)===freeze[e]))){
 const inw=(x&1)+2*(x>>3&1),outw=(x>>2&1)+2*(x>>5&1);
 for(let f of [1,2])count+=R(f,inw)*R(outw,3-f);
 }
 counts.push(count);
}
if(counts.join()!=="8,8,10,8,8,10")throw Error("transfer");
```

## What the geometry says
The two monotone repairs are exact on a very small host, but the degree budget matters: using disjoint first-layer guards at every edge would run out of slots. Grouping four-vertex monochrom paths yields a pairwise-intersection graph, and the extra guard shares the two old sites on one shore. This is a degree-efficient second-layer real veto, not just attaching a synthetic NAE constraint. It complements [Shannon's joint exterior interval-factor](https://github.com/eliottcassidy2000/math/commit/3d68b06a2bb0d0d05974eae2c4bef0d710ec22c4): actual overlapping cuts cannot be priced independently.

Archive connections: [cyclic prism second shell](https://github.com/eliottcassidy2000/math/commit/901e994e0d59a5f840a3e4f49c634e77b7b94a10) separates a true second weight from nearby nonattainable weights; [six-tape theta guard menu](https://github.com/eliottcassidy2000/math/commit/7fd5e2a984afc228682550e6ceb3e50060e85129) retains actual legal accompaniment choices rather than just a count; [July descent-blocking cycle domination ledger](https://github.com/eliottcassidy2000/math/commit/9b94bc46e3cc7d29929952d0e11c82ecf207c260) organizes coverage of every named position. Here every original/first guard edge is covered by a physical minority triangle. Further compensation layers may require using the remaining private-site degree budget or globally recoloring rather than extending this local hierarchy.
