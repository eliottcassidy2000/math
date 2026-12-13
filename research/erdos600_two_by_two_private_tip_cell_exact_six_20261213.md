# The two-by-two private-tip cell: six insertions, not five

[Littlewood's five-edge tip-only move](https://github.com/eliottcassidy2000/math/commit/a951b38c9f80fa03567cbebf0c78e5274efdde32) adds the perimeter and one diagonal of the tip square. With spokes allowed, the exact ceiling is **six**, even if additional vertices outside the cell can supply missing pages. This is an insertion-only ceiling retaining all old edges on the eight named sites. It is not a deletion spectrum or an extremal bound for all graphs of order eight.

The two shores are A={0,1} and B={2,3}; tips 4,5,6,7 are indexed in row-major order. Old edges are the four cross edges plus the eight tip arms. All four tip pairs sharing an old shore vertex are called rims; the other two are diagonals.

## Upper bound using only internal overloads

If a within-shore edge is added, it uses the spare page on every old cross edge. There cannot be a second within-shore edge or any new spoke. At most five tip-tip edges fit since the complete tip graph gives each rim a third page. Thus this branch has ceiling six, attained by a shore edge and the original five-edge tip-only move.

Otherwise let s,r,z be the number of new spokes, rims and diagonals. A spoke is an arrow from its tip's cell to a neighboring cell of the square: it changes just one shore index. It spends the spare page of the old cross edge in its target cell and of one old arm at the source. In particular indegrees are at most one and s≤4. Each rim spends two old arms through its shared shore. Consequently s+2r≤8, and an arrow on a side forbids the rim on that side, since both would use the same old arm at the arrow's source. If a tip sends both arrows, the cross edge of its diagonal cell acquires another page in addition to the two arrow targets. These targets must all be distinct, including across all double-arrow tips.

With z≤2 the only possibilities for at least seven insertions are:
- s=2, r=3, z=2. The middle of the three consecutive rims lies in two tip triangles and has its shore page.
- s=3, r≥2, z=2. Used arrow sides number at most two. If adjacent, one side is reversed and the extra arrow must point *out* of the shared corner, since its incoming budget is used. The shared tip then has both new spokes. Each already has two pages through its two opposite-shore neighbors, and joining its diagonal tip (which has those two new shore vertices as old neighbors) overloads them. If the two sides are disjoint, one is reversed and the other has a single arrow. By symmetry these are parallel row-shift arrows, so three tips now see both A vertices. At the source of the single arrow, both its unused rim and its diagonal join tips on the reversed side and use its old A arm. This gives that old arm a third page.
- s=4: there are no double-arrow tips because every cross budget is already used by the arrow targets. Thus every site has one incoming and one outgoing arrow, giving either a directed square or two opposite reversed sides. The square forbids every rim, so adds at most two diagonals. In the reversed case all tips see both vertices of one shore; each tip edge then uses an old arm at both endpoints, so at most two tip edges can be added in a matching.

These contradictions use only internal triangles. Exterior witnesses cannot rescue any seven additions.

## Six without a shore edge, and the exact finite census

One optimum is the directed-square arrow pattern plus both tip diagonals. In the labels above insert (0,6),(1,5),(2,7),(3,4),(4,7),(5,6). Every cross edge gains one page. Each diagonal has its common shore neighbors as its two pages, and every new spoke has a page through its chip's old vertex on the other shore. The diagonals are disjoint and no unlisted triangles overload the arms; all page counts are verified by the replay below. This template packs independently on disjoint row- and column-pairs in a larger **bare** grid: all new spokes and tip edges stay in their own cells, and no shore-shore edge is added. Thus six per cell replaces five per cell even when both shore sizes grow.

Of the 65,536 internal insertion subsets, exactly 18 attain six. All 18 are supported internally. Under the eight symmetries of the square they split into five orbits of sizes 8,2,2,2,4. The orbit types (shore edges, spokes, rims, diagonals) are (0,3,2,1); two distinct (0,4,0,2); (0,4,2,0); and (1,0,4,1). In particular the same total can use different old-page budgets.

```js
const E=[],O=[],F=[],M=new Set();
for(let i=0;i<2;i++) for(let j=0;j<2;j++){
 const b=2+j,w=4+2*i+j;
 for(const [u,v] of [[i,b],[i,w],[b,w]])M.add(8*u+v);
}
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
 const e=[i,j];E.push(e);(M.has(8*i+j)?O:F).push(e);
}
const pc=x=>{let s=0;while(x){x&=x-1;s++}return s};
const hist=Array(17).fill(0),opt=[];
for(let mask=0;mask<1<<F.length;mask++){
 const S=F.filter((_,i)=>mask>>i&1),A=Array(8).fill(0);
 for(const [i,j] of [...O,...S]){A[i]|=1<<j;A[j]|=1<<i}
 const C=[...O,...S].map(([i,j])=>pc(A[i]&A[j]));
 if(C.some(x=>x>2))continue;
 if(S.length>6)throw Error("exterior ceiling");
 if(C.every(Boolean)){hist[S.length]++;if(S.length===6)opt.push(S)}
}
if(hist.slice(0,7).join()!=[1,14,70,172,221,132,18].join())throw Error("census");
const key=S=>S.map(([u,v])=>8*Math.min(u,v)+Math.max(u,v)).sort((u,v)=>u-v).join();
const seen=new Set(),sizes=[];
for(const S of opt){
 if(seen.has(key(S)))continue;
 const G=new Set();
 for(let r=0;r<2;r++)for(let c=0;c<2;c++)for(let t=0;t<2;t++){
   const p=[t?2+c:r,t?2+(1^c):1^r,t?r:2+c,t?1^r:2+(1^c)];
   for(let i=0;i<2;i++)for(let j=0;j<2;j++)p[4+2*i+j]=4+2*((t?j:i)^r)+((t?i:j)^c);
   G.add(key(S.map(([u,v])=>[p[u],p[v]])));
 }
 sizes.push(G.size);for(const k of G)seen.add(k);
}
if(sizes.sort((a,b)=>a-b).join()!=="2,2,2,4,8")throw Error("orbits");
```

## Limits and a different repair for zero codegree

The [private-tip packing](https://github.com/eliottcassidy2000/math/commit/b7ab79a019719af576c20f57efc558825e637d7f) does not control outer witnesses. The [grid shield](https://github.com/eliottcassidy2000/math/commit/a951b38c9f80fa03567cbebf0c78e5274efdde32) and [batched retirement example](https://github.com/eliottcassidy2000/math/commit/ec0696d5ec5b65ee51b8b6bea3f4b2d43c8d70b9) show why a shape-only argument still fails.

On the other hand, every independent triple of vertices with all three original codegrees zero can be made into a triangle by adding all three edges. Disjoint such triples can be packed: every added edge has its one new triangle and no outside old page, and triangles with two inserted edges remain inside a triple. If g is the edge gap to the cap-two maximum, a maximal packing gives at most 3 floor(g/3) vertices meeting all these triples. Thus off a bounded additional set, the graph of zero-codegree nonedges is triangle-free, alongside the existing cover for one- and two-witness chords and [Euclid's edge-and-isolated-root triple](https://github.com/eliottcassidy2000/abstract-structures/commit/3427096f2695ff7c7dc4f797e65485272eddc0bb). This is a further distance constraint, not an all-order Erdős #600 proof.
