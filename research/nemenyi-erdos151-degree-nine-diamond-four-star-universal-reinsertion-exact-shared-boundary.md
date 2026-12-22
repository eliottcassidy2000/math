# Erdős #151: four-star shared-boundary compiler for the edge-only/P3 diamond subclass

2026-12-22. **Scope correction after independent audit:** the 6,347,808 tests below prove universal removal only for the two middle-P3/eight edge-plus-isolate tip-chart subclass. A link edge joining two degree-four sites can itself have book three in the host (a 4,4,3 triangle). Thus a genuine high diamond may sit in a larger induced high-site pattern, including the C4 chart at a middle endpoint. The initial universal claim for all physical diamonds is withdrawn. In a widened exact replay allowing all high-site marked adjacent pairs at tips, the third middle chart, and the necessary condition that no outer port high at a middle is high at a tip, there were 1,152 empty intersections among 20,709,576 tests across 1,794 cross-sign contexts, so further physical consistency or reinsertion is needed. These are abstract collar failures, not actual minimal obstructions. The restricted finite theorem below remains valid.

## 1. Shared geometry (not independent six-port banks)

Let diamond U have central edge uv and nonadjacent tips w,x, faces uvw and uvx. All five diamond edges have book four. Apply the [75-type reduced link atlas](https://github.com/eliottcassidy2000/math/blob/504d4241ba8978d317d002087aefee3f96d35ed9/research/shannon-erdos151-degree-nine-five-page-double-star-extension.md) and [surface classification](https://github.com/eliottcassidy2000/math/blob/418708d1b0ac13b147a6d4493fd3e37162d0123e/research/shannon-erdos151-degree-nine-four-page-platonic-surface-catalog.md). For this restricted subclass assume the induced graph on degree-four sites in the link at u is the path w-v-x plus one isolate; at v likewise. (This is an extra hypothesis, not implied merely by the high-face diamond.) The two P3 charts from the [wheel extension](https://github.com/eliottcassidy2000/math/blob/77364a6b4a68e8b7c199bd67fd64658eab417a52/research/kaczynski-erdos151-degree-nine-four-spoke-wheel-module-extension.md) force:
- Y={y0,y1} common outside neighbors of u,v, seeing neither tip.
- A={a0,a1,a2} common outside neighbors of u,w,x, not v; B={b0,b1,b2} common outside neighbors of v,w,x, not u.
- At u the outside link consists of y0,y1,A plus a private-to-U site z_u, linked to both Y and exactly two A. Optionally one extra edge connects the omitted A site to either Y site. At v exactly the same description using B.
The groups are disjoint by K4-freeness. At each tip, the external neighbors are exactly A,B and a single z_tip (since the two adjacent internal sites u,v have three external ports each, no overlap). Both tips see the ALL-SAME A and B sets; in particular every A--B cross edge and its frozen color is common to their two local charts. The tips' z sites can be treated independently, even if they happen to coincide, an overestimate of the possible signings.
Assume each tip's induced degree-four-site graph is one edge plus isolate: there are exactly eight such charts in the atlas (enumeration below). Removing u,v gives a graph on A,B,z_tip, with cross A--B edges and z edges. The pair of tips must have the same cross board, not independently chosen boards. This matching is the essential extra information beyond paired-star entropy.

## 2. Exact interface computation

Delete U and take any triangle-NAE coloring of the remaining graph. A feasible local spoke word satisfies each frozen reduced-link edge ab of color c: it is forbidden for both spokes to equal c. Use little-endian masks.

At either central vertex compute every feasible 5-bit interface word (two Y bits, then three A or B bits), existentially deleting its z bit. Across all named chart variants and frozen signs, there are 223 distinct banks, 120 inclusion-minimal. Pair two central banks. For each u word and v word, a central edge color c is allowed iff neither Y port gives a monochromatic triangle. Record just (u's A word, v's B word, c), 128 possible summaries, since no subsequent condition reads the Y bits. There are 4,063 distinct summary sets from pairs of minimal central banks; 558 inclusion-minimal.

At a tip, enumerate every feasible outside spoke word on A,B (delete z_tip). For a central summary (a,b,c), test both tip interior edge colors j,k. Neither j nor k may match both star spokes on any of its three port pages; moreover j,k,c must not all agree. Thus each tip bank projects to a set of accepted central summaries. The two tips may have independent z-link signs, but their A--B board and frozen cross-edge signing must be identical. Under all within-triple permutations and interchange of A,B there are 126 distinct cross boards and 216 (cross board, z-neighbor mask) types. These give 882 distinct cross-board/sign contexts. For each context take minimal tip summary sets, a total of 3,564 over all contexts.

The test: for every pair of these tip summaries within the SAME context, intersect their allowed summaries with every minimal central summary bank. **All 6,347,808 tested intersections are nonempty**. Taking inclusion-minimal banks loses no possible failure (a larger set makes an intersection easier). Therefore all arbitrary frozen inputs admit a simultaneous u,v,w,x extension. This includes sign assignments that would not be legal on the rest of the graph, so no omitted exterior constraints are needed. By vertex minimality this eliminates diamonds satisfying the stated induced high-site chart hypotheses.

## 3. Standalone small replay on the audited atlas
The eight arrays are named adjacency bit masks for the hostile nine-site links of max degree four whose degree-four-induced graph consists of one edge plus an isolate. They were independently regenerated by adding each independent neighborhood and color-refinement canonicalization (triangle-free unlabeled counts 1,2,3,7,14,38,107,410,1897), filtering edge bipartization >1 and max degree<=4. They are also obtained from the exact six-core enumeration [here](https://github.com/eliottcassidy2000/math/blob/8c22151a903336b235e9d146393eb674f7cd211b/research/shannon-erdos151-nine-site-six-frozen-cores-and-movable-banks.md), which has 75 hostile residual types. The two central charts are the P3 types established in the wheel paper. The remainder is an exact self-contained check of all named signs and all possible root alignments.

```js
function pc(x){let n=0;while(x){x&=x-1;n++}return n}
const bit=i=>1n<<BigInt(i);
function feasible(n,edges,c){let a=[];for(let x=0;x<1<<n;x++)if(edges.every(([i,j],k)=>!((x>>i&1)===(x>>j&1)&&(x>>i&1)===(c>>k&1))))a.push(x);return a}
function minimal(m){let a=[...m.values()].sort((x,y)=>x.n-y.n),k=[];for(let x of a){if(k.some(y=>(x.mask&y.mask)===y.mask))continue;k.push(x)}return k}
function popB(x){let c=0;while(x){x&=x-1n;c++}return c}
let banks=new Map;
for(let i=2;i<5;i++)for(let j=-1;j<2;j++){
 let ed=[0,1,2,3,4].filter(x=>x!==i).map(x=>[x,5]);if(j>=0)ed.push([i,j]);
 for(let c=0;c<1<<ed.length;c++){
  let vals=[...new Set(feasible(6,ed,c).map(x=>x&31))],mask=vals.reduce((r,x)=>r|bit(x),0n);
  banks.set(mask.toString(),{mask,n:vals.length,vals})
 }
}
let cen=minimal(banks);
if(banks.size!==223||cen.length!==120)throw Error('center count');
function okEdge(a,b,c,mask){return c===1?!(a&b&mask):!((~(a|b))&mask)}
let pairMap=new Map;
for(let u of cen)for(let v of cen){
 let mask=0n;
 for(let s of u.vals)for(let t of v.vals)for(let c=0;c<2;c++)if(okEdge(s,t,c,3))mask|=bit(((s>>2)*8+(t>>2))*2+c);
 pairMap.set(mask.toString(),{mask,n:popB(mask)})
}
let central=minimal(pairMap);
if(pairMap.size!==4063||central.length!==558)throw Error('pair count');
const H=[
[224,192,64,384,384,257,263,27,120],
[96,192,192,384,384,257,263,30,120],
[224,224,64,384,384,259,263,27,120],
[224,96,192,384,384,259,263,29,120],
[80,224,192,384,385,258,263,30,120],
[240,224,448,384,257,259,7,15,60],
[240,160,448,448,257,259,13,15,60],
[240,176,448,448,259,259,13,15,60]
];
let tipTypes=new Map,perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
for(let A of H){
 let Q=A.map((a,i)=>pc(a)===4?i:-1).filter(i=>i>=0),E=Q.flatMap(i=>Q.filter(j=>i<j&&A[i]>>j&1).map(j=>[i,j]));
 if(E.length!==1)throw Error('atlas');
 let[u,v]=E[0],X=[...A.keys()].filter(i=>i!==v&&(A[u]>>i&1)),Y=[...A.keys()].filter(i=>i!==u&&(A[v]>>i&1)),Z=[...A.keys()].filter(i=>i!==u&&i!==v&&!X.includes(i)&&!Y.includes(i));
 if(X.length!==3||Y.length!==3||Z.length!==1||X.some(x=>Y.includes(x)))throw Error('ports');
 for(let swap of [0,1])for(let p of perms)for(let q of perms){
  let L=swap?Y:X,R=swap?X:Y,P=[...p.map(i=>L[i]),...q.map(i=>R[i]),...Z],cm=0,zm=0;
  for(let i=0;i<3;i++)for(let j=3;j<6;j++)if(A[P[i]]>>P[j]&1)cm|=1<<(3*i+j-3);
  for(let i=0;i<6;i++)if(A[P[i]]>>P[6]&1)zm|=1<<i;
  if(!tipTypes.has(cm))tipTypes.set(cm,new Set);tipTypes.get(cm).add(zm)
 }
}
if(tipTypes.size!==126||[...tipTypes.values()].reduce((r,s)=>r+s.size,0)!==216)throw Error('type count');
let okword=Array.from({length:64},(_,w)=>{let m=0n;
 for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<2;c++)
 if([0,1].some(j=>[0,1].some(k=>!(j===k&&k===c)&&okEdge(a,w&7,j,7)&&okEdge(b,w>>3,k,7))))m|=bit((8*a+b)*2+c);
 return m
});
let tested=0,contexts=0,minTips=0;
for(let[cm,Zs]of tipTypes){
 let cross=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(cm>>(3*i+j)&1)cross.push([i,j+3]);
 for(let cc=0;cc<1<<cross.length;cc++){
  contexts++;let tmap=new Map;
  for(let z of Zs){
   let ed=cross.concat([0,1,2,3,4,5].filter(i=>z>>i&1).map(i=>[i,6]));
   for(let c=0;c<1<<pc(z);c++){
    let vals=feasible(7,ed,cc|(c<<cross.length)),mask=vals.reduce((r,w)=>r|okword[w&63],0n);
    tmap.set(mask.toString(),{mask,n:popB(mask)})
   }
  }
  let tips=minimal(tmap);minTips+=tips.length;
  for(let i=0;i<tips.length;i++)for(let j=i;j<tips.length;j++){
   let t=tips[i].mask&tips[j].mask;
   for(let o of central){tested++;if(!(t&o.mask))throw Error('unextendible diamond')}
  }
 }
}
if(contexts!==882||minTips!==3564||tested!==6347808)throw Error('receipt count');
console.log({contexts,minTips,tested,fail:0})
```
Result: {contexts:882,minTips:3564,tested:6347808,fail:0}. All operations use exact integers and BigInt. The smaller central-mask set has minimum cardinality 40 of 128. No probabilistic assumptions about frozen edges were made.

## 4. Archive bridges
- [March diagonal diamond codec and two tournament staircases](https://github.com/eliottcassidy2000/math/commit/2867a7b760f99dc3e4eb8ba210584f6e76b2fdf3): splitting the diamond into its two triangular halves while retaining the interface rather than duplicating it.
- [August THM-4114 boundary-state gluing; Petersen disjoint support vs K4 dot product six](https://github.com/eliottcassidy2000/math/commit/a06f96131ba152d7a42c321533b91790fe8d7c23): exact support intersections rather than comparing counts or independent choices.
- [October norm-seven root-stack gluing and exact sheet decoder](https://github.com/eliottcassidy2000/math/commit/6f34cc9e5c627d3128a1b98e39e46fbccaa7df53): project hidden coordinates while retaining the common carrier and verify using integer receipts.

The triangle-only high module (three different common triples) is not this geometry. A universal three-star insertion cannot be inferred from the diamond. Nor is the full physical diamond eliminated; the 4,4,3 collar guard above is essential. Remaining degree-nine and general #151 are open.
