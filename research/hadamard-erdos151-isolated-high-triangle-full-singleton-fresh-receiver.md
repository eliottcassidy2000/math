# Isolated high triangle: forced singleton stars and a fresh second receiver

2026-12-22. The earlier pinch elimination leaves isolated high triangles and nonsurface four-page edges as separate branches of the degree-nine K4-free NAE problem. This note extends [the 111 bad three-bank source types](https://github.com/eliottcassidy2000/math/commit/913465d7d5f87a18c9465b2d1815fef0339b42a8) and [private-hub single-word repair](https://github.com/eliottcassidy2000/math/commit/16f48354c8217741490b9acdea5405616159a4ed). It is an exact local reduction, not a completion of the isolated triangle.

## 1. Every actual failing three-star palette pins the entire private star

Regenerate the 2514 physical frozen source palettes: 2496 with bank sizes (2,2,2), 18 with (5,5,5). For each of the three private hubs z, keep the other two star banks and the frozen cross edges of its own center fixed. Enumerate all 16 possibilities for the four z-to-regular-port edge colors; recompute the center bank, then glue with the other two as in the original 64-bit relation compiler.

For all 7542 choices (7488 of two-word type and 54 of five-word type) there is exactly ONE forbidden private word, its actual original color word. In the natural two regular-pair order every forbidden word has one one in each pair. Thus if an actual coloring outside the central triangle cannot be repaired, the z star has a singleton feasible projection in precisely that word. (Existence is automatic from the actual coloring of the exterior. No empty-bank assumption needed.)

In the 93-type four-page marked root atlas, the only singleton words of weight two are:
```
id       B  A                 Q word     full B word  number per Q
2514096  3  2,9,9,14          9 or 6     9 or 6       4
2514352  3  6,9,9,14          9 or 6     9 or 6      16
2514160  3  9,9,10,14        12 or 3     9 or 6       4
2514416  3  9,9,14,14        12 or 3     9 or 6      20
```
The paired columns correspond respectively. Here B bits name P3 middle 0, ends1,2, isolate3. There are exactly 88 labeled frozen singleton inputs. Crucially, each has exactly ONE full eight-bit legal star assignment, not merely a unique port projection. In every type its two A-mask-9 twins have equal colors, and the two B end bits differ. This is the exact eight-coordinate decoder of what previously looked like one four-bit pin.

## 2. Transfer a forbidden word to a new physical receiver

For each of the 88 sources and each of the four B positions h, delete the hub z and h along with the original centers. Fix the other frozen link edges at z; treat the colors of the h spokes to their common neighbors as an arbitrary word w. Choose a z outside-spoke vector (excluding h) and z-h edge bit so that the z reduced-link triangles are legal and the four z-A bits differ from the unique old q. The latter is sufficient for the original triangle glue, by section 1. This transfer is directly valid if h is outside the original central stars (so it has no adjacency to their center vertices). An h word is forbidden exactly when this finite lift test fails.

Exact bad-word cardinality table, for h=B0,B1,B2,B3 in order, histogram over labeled source signs:
```
2514096: (1,1,1,1)×8
2514352: (1,2,2,1)×8, (1,2,1,1)×4, (2,1,1,1)×8,
         (2,1,2,1)×4, (2,2,1,1)×4, (1,1,2,1)×4
2514160: (1,1,1,2)×8
2514416: (1,3,2,2)×8, (1,2,3,2)×8, (1,3,1,3)×4,
         (2,2,1,3)×8, (2,1,2,3)×8, (1,1,3,3)×4
```
Every source has at least one singleton transfer; every position admits at most three forbidden words. The old physical word is forbidden, as expected from unique original star colorability. Words are two, three or four bits depending on the page of z-h, so this is not a generic unmarked equal-sized count.

Replay using the four marked root charts from the original atlas (or the A masks and B=3 above):
```js
for (let A of [[2,9,9,14],[6,9,9,14],[9,9,10,14],[9,9,14,14]]) {
 let E=[[4,5],[4,6]],hist={};
 for(let u=0;u<4;u++)for(let v=0;v<4;v++)if(A[u]>>v&1)E.push([u,v+4]);
 for(let c=0;c<2**E.length;c++){
  let X=[];for(let x=0;x<256;x++)if(E.every(([u,v],i)=>!((x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1))))X.push(x);
  let Q=[...new Set(X.map(x=>x&15))];
  if(Q.length!==1||Q[0].toString(2).replaceAll("0","").length!==2)continue;
  if(X.length!==1)throw Error("not fully pinned");
  let q=Q[0],row=[];
  for(let h of [4,5,6,7]){
   let P=E.filter(e=>e.includes(h)).map(([u,v])=>u===h?v:u),bad=0;
   for(let w=0;w<1<<P.length;w++){
    let ok=false;
    for(let x=0;x<256&&!ok;x++){
     if(x>>h&1||(x&15)===q)continue;
     if(E.some(([u,v],i)=>u!==h&&v!==h&&(x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1)))continue;
     for(let k=0;k<2;k++)if(P.every((v,j)=>(x>>v&1)!==k||(w>>j&1)!==k))ok=true
    }
    if(!ok)bad++
   }
   row.push(bad)
  }
  hist[row]=(hist[row]||0)+1
 }
 console.log(A,hist)
}
```

## 3. A fresh receiver always exists, even with arbitrary named-site overlap

The 2514 sources give 81 distinct named unsigned three-center collars (63 two-word,18 five-word), on original centers0,1,2; common triple labels 3..5,6..8,9..11; private hubs12..14. In each collar and each choice of center u, align its own root chart relative to private z, then keep only the incompatible pairings in the 93-root atlas (a universally compatible pair would already give a deletion repair). The aligned possible singleton z types are precisely the four above after restriction to weight-two singleton banks.

For each such z chart, embed its remaining B sites in the already named collar or in new distinct sites. Known possible sites are the opposite (third) triple and the other two hubs; enforce every specified incidence AND nonincidence from the old three named center links. Unknown edges are relaxed. Enumerate all partial injective identifications of B0..B3 with those five candidates, naming the new sites sequentially; require the A-B and B-B specified incidence words to agree wherever already known. There are 61,542 relaxed embeddings and NONE has all four B sites already named. Thus in every physical frozen failure at least one B vertex is genuinely outside all three central neighborhoods. This legitimizes the transfer in section 2: a fresh receiver is not just a new label for a prior port. Conservatively allowing every singleton sign on each surviving chart and taking the best fresh position yields the following bound histogram (embeddings, worst-case minimum number of forbidden words on a fresh site):
```
2514096  1:14220
2514352  1:16704  2:1800
2514160  1:17208  2:468
2514416  1:2268   2:5382  3:3492
```
No exclusions based on unverified outside incidence or page count were made. To reproduce this embedding census: use the `record`, `bad`, `maps` and source sign loops in the cited three-bank compiler. Strip signs, keep distinct `totalE.map(e=>e.map(([a,b])=>[a,b]))` for legal exterior source triples. In each geometry generate the 15x15 partial adjacency matrix by marking all three central neighborhoods and all pairs in each center's seven exterior sites, 1 or 0; otherwise unknown. Mark u's four neighbors of z as actual A, and its two other central vertices and two extras as B. Canonicalize via the atlas B permutations and sorted A masks; store the corresponding physical port ordering. Enumerate only incompatible atlas pairings `[uID,zID,p,0]` (invert `p` if root order reversed), retaining the four listed zIDs. Deduplicate aligned (B,A). For each B label in order, try each unused opposite-triple/other-hub label and one next new label. Reject a candidate if an already specified A-B or earlier B-B incidence disagrees. Count new labels as fresh. The outputs above are for precisely this relaxed filter, not a hidden assumption that all embeddings exist. They sum to 61,542.

In a minimum obstruction the next actual fresh receiver must thus have a bank contained in a named set of one, two, or three explicitly computed words. This turns the entire isolated-high-triangle failure into a bounded interface propagation at PRIVATE exterior sites. The unresolved task is to eliminate the small next receiver (or combine several), not to reclassify triangle's three-star banks.

Archive links: [marked successor and terminal patch replacement](https://github.com/eliottcassidy2000/math/commit/3f218bec77bd5a860c8b347ae6f23500c48d9318) preserves labels as the boundary moves; [rooted comparison distance](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) makes a truly fresh site distinguishable from a previously measured port; [June LRC delayed depth-four obstruction](https://github.com/eliottcassidy2000/math/commit/8eea1a3e876cebe526e6d84038a21cfd5ff7a6e0) suggests eliminating the next small pinned window by adaptive extension. This is the finite cover-to-decoder structure of Poveda's manuscript, without claiming its large-cardinal consequences.
