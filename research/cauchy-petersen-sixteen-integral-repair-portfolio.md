# Sixteen integer drawings are necessary and sufficient for the sixty Petersen two-edge repairs

The [common-frame bound](https://github.com/eliottcassidy2000/math/blob/60cb076c924d133c84bb183cf173486efb8544f8/research/cauchy-petersen-common-integral-repair-frames.md) gave 16–18 frames without the requirement that every frame serve four repairs. The lower endpoint is sharp. **Twelve two-crossing frames and four three-crossing frames partition the sixty planar two-edge deletion masks**, with no repeated mask. All frames can have integer coordinates and lengths on the full fifteen-edge Petersen graph, with no bends.

The three-crossing frames are essential to this construction. If every frame serves four repairs, the sharp number stays 18; the [signed integral obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/951e3306b491a6a3c03487b70bf6ba5c7f1a8f4c/abstract-concepts/petersen-crossing-repair-signed-integral-cover-obstruction.md) prevents an exact uniform once-cover using only those frames even with signed coefficients. The 16-frame solution avoids that sublattice by using the size-three rows.

## Lower and upper certificates

For a fixed drawing the two-edge repair masks are the two-vertex covers of its crossing graph: the crossing graph has one vertex per original edge, and an edge per proper crossing pair. Petersen minus any one edge is nonplanar. If there are two disjoint crossing pairs, there are at most four two-vertex covers; otherwise the crossing graph is a star or a triangle, and only the triangle has no one-vertex cover. Thus if fifteen drawings cover the sixty masks, every one serves four and there can be no overlap. This is excluded by the previous 18-frame theorem, or by the signed obstruction. Fewer than fifteen are excluded by the four-repair bound.

For the upper bound the replay gives at most three actual coordinate types (separate rows in the fixture array permit an unused comparison) and sixteen explicit relabelings. It checks strict general position, identifies crossing pairs by oriented areas, tests every two-edge deletion, and verifies the exact partition. Perturb each coordinate type using [Corvaja–Turchet–Zannier](https://link.springer.com/article/10.1007/s10711-025-01019-0), Theorem 1, as in the earlier note: Petersen has maximum degree three, so rational-distance density lets each newly placed vertex satisfy the distances to its at most three already placed neighbors. The orientations are strict and stable in small neighborhoods. Clearing coordinates and lengths together leaves crossings unchanged; if desired, also clear the rational crossing intersections and the split-segment lengths. The exact fixtures certify order types; their raw integer coordinate distances need not themselves be integers.

## Archive crosswalk and scope

The [five-label atlas](https://github.com/eliottcassidy2000/math/blob/3060d3a180007136fdd99e6074a9027a79b59a36/05-knowledge/results/planar_shadows_petersen_switching_20261116/README.md) and the [six-label line graph](https://github.com/eliottcassidy2000/math/blob/c178c8b2b45bdf0145d1156782e6cd0938cd4167/research/petersen-planar-repair-graph-is-line-k6.md) distinguish legal repairs from co-realizable batches. The [integer-flow exits](https://github.com/eliottcassidy2000/math/blob/e2d995a66342d88d6bd15a1e2916586cd614891a/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md) preserve different ledgers on contraction and suppression. The [unit-distance spaces](https://github.com/eliottcassidy2000/math/blob/5204d5d3d028404ae531f9964fcd2e51e1ca6c04/05-knowledge/results/hardy_kuratowski_seven_edge_realization_spaces_20261212.md) are a different metric requirement. The signed-obstruction comparison is the analogue of the [Codazzi diagonal observation](https://github.com/eliottcassidy2000/abstract-structures/blob/36cbbbb28839e6c5d8ac5c697b86994b9bbaf8df/abstract-concepts/regular-graph-codazzi-hidden-minima-twin-criterion.md): keeping only the individually extremal class can lose a global optimum; the two observables themselves are not identified.

This covers the sixty **two-edge** repairs only, not the five later [genuine three-edge repairs](https://github.com/eliottcassidy2000/math/blob/b649aaa66099779a7954438293d84d63f384e8ab/research/hardy-petersen-minimal-planar-deletion-sets-and-reliability.md). Each of the 16 listed frames misses all five of those triples. No claim about Pollock representation counts or the whole proof of Kintali's planar drawing preprint is made.

## Exact replay

```js
const P=[[[127,136],[176,-49],[41,4],[-305,-23],[5,-81],[79,-64],[29,168],[222,384],[59,62],[250,-72]],[[127,136],[10,-80],[41,4],[-305,-23],[5,-81],[79,-64],[29,168],[222,384],[59,62],[250,-72]],[[127,136],[50,-75],[41,4],[-305,-23],[5,-81],[79,-64],[29,168],[222,384],[59,62],[250,-72]],[[127,136],[176,-49],[41,4],[-305,-23],[-190,65],[79,-64],[29,168],[222,384],[59,62],[250,-72]]], cert=[[0,[1,0,2,4,3]],[0,[2,1,4,0,3]],[0,[2,0,4,1,3]],[0,[1,0,3,4,2]],[3,[3,0,1,2,4]],[0,[4,0,3,1,2]],[0,[4,1,3,0,2]],[0,[2,0,1,4,3]],[0,[4,3,2,0,1]],[0,[4,0,2,1,3]],[0,[4,1,2,0,3]],[0,[3,1,0,4,2]],[3,[3,0,4,2,1]],[0,[4,3,2,1,0]],[1,[3,2,4,0,1]],[1,[3,2,4,1,0]]];
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const V=pairs(5), E=pairs(10).filter(([i,j])=>V[i].every(x=>!V[j].includes(x)));
const orient=(P,i,j,k)=>{let [[a,b],[c,d],[e,f]]=[i,j,k].map(x=>P[x]);return (c-a)*(f-b)-(d-b)*(e-a);};
const legal=(i,j)=>E[i].every(x=>!E[j].includes(x))&&E[i].some(a=>E[j].some(b=>V[a].every(x=>!V[b].includes(x))));
const all=pairs(15).filter(([i,j])=>legal(i,j)).map(e=>e.join(","));
const seen=new Set();
let sizes=[];
for(let [w,p] of cert){
 const Q=Array(10);
 V.forEach((v,i)=>Q[V.findIndex(z=>v.every(x=>z.includes(p[x])))]=P[w][i]);
 for(let [i,j] of pairs(10))for(let k=j+1;k<10;k++)if(!orient(Q,i,j,k))throw Error("degenerate");
 const X=pairs(15).filter(([i,j])=>{let [a,b]=E[i],[c,d]=E[j];return orient(Q,a,b,c)*orient(Q,a,b,d)<0&&orient(Q,c,d,a)*orient(Q,c,d,b)<0;});
 const works=pairs(15).filter(([i,j])=>X.every(e=>e.includes(i)||e.includes(j))).map(e=>e.join(","));
 sizes.push(works.length);
 if(X.length!==(w===0?2:3)||works.length!==(w===0?4:3))throw Error("block");
 for(const a of works){if(!all.includes(a)||seen.has(a))throw Error("not a partition");seen.add(a);}
}
if(cert.length!==16||all.length!==60||seen.size!==60||sizes.filter(x=>x===4).length!==12)throw Error("cover");
```
