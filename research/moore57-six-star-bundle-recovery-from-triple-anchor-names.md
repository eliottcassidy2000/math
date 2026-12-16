# Recovering the three Latin bundles before reading a carry

Work in the local six-star, twelve-opposite-packet parity-only model, with the [three paired transfer bundles](https://github.com/eliottcassidy2000/math/blob/ca36acbb8b83c00e6f146dda70c310222e02b118/research/moore57-six-star-twelve-forces-paired-transfer-bundles.md). The twelve named five-blocks and their anchor incidences are given; the partition into bundles of four and the matching of bundles to the three star pairs need not be given. This is not a full Moore completion.

## The bundle partition costs zero carries

Form a graph on the twelve named opposite packets, joining two if they **never occur together at a triple anchor**. Its only 4-cliques are precisely the three bundles. This recovers the partition without knowing any transfer direction or any star-to-bundle assignment.

Indeed every exceptional anchor has one transfer on each of the three disjoint pairs and is a triple. Any nonexceptional anchor containing a particular transferred packet must also contain its reverse transfer in the same bundle: along that pair the coverage differences must cancel. There are only two potential reverse packets. Linearity of the five-block system means the original packet and either reverse packet can meet at most once. Thus each packet occurs at at least three exceptional triples. In each other bundle these triples meet different packets, again by linearity. Consequently any packet has at most one noncooccurrence neighbor in each other bundle. Within a bundle every pair is a noncooccurrence edge. A four-clique that straddles bundles would by pigeonhole have two vertices in one bundle and a vertex in another, which is forbidden. This applies to the full and both punctured tables. If a nonexceptional anchor covers two reverse pairs from distinct bundles, one may ignore it for this partition step; the proof still uses only the triple names.

The same data recover the independent direction slots once the star pairs are assigned. Within each bundle join two packets when they share a nonexceptional anchor. This graph is bipartite by transfer direction and has no isolated vertex: each packet has at most four exceptional triples, as each meets a different packet in every other bundle. If m is the number of exceptional triples, the graph of each bundle has (20−m)/2 edges, since nonexceptional anchors contribute twice and each triple uses one packet from that bundle. Thus m=16 gives a matching and two direction bits; m=14 gives a three-edge path and one direction bit; m=12 gives K2,2 and one direction bit. This recovers the split up to the independent component flips, with no carry reads. Compare [the exact known-star-pair decoder](https://github.com/eliottcassidy2000/math/blob/d7d07d8e803054d0be5823cb5ba380b471ec0666/research/moore57-six-by-twelve-latin-carry-exact-seven-four-reads.md).

## Unknown star-pair assignment has a genuine extra cost

For the explicit pair/triple-only Latin charts, after recovering the bundle partition but before assigning the six named stars, there are 90 assignments of the stars to three labeled unordered pairs. Thus there are 90·64=5,760 oriented states in the full chart and 90·8=720 in the punctured charts. At a triple, uniform relabeling of the stars makes the three occupied stars a uniform 3-subset. A carry query on a named star pair returns 1 for exactly one fifth of the states. At a private pair anchor it returns 1 for one fifteenth. A first nonconstant carry therefore has a branch of size at least four fifths of the state space, giving the initial 14 and 11 lower bounds. A three-query all-zero branch improves these to **15 and 12**. Indeed each affirmative event deletes at most one fifth of the initial states, even when its query was chosen after earlier zero answers. Thus at least two fifths survive three zeros: 2,304 or 288 candidates. They require twelve or nine more binary answers. This assumes the pair/triple-only examples with no fourfold private anchors.

Three transfer cards: [named pair-orbit splitting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-phase-quotient/weighted-pair-orbit-integer-split.md), [the marked-overlap geometry of matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/diagonal-frames-and-holonomy.md), and [read-before-pooling at two ends](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pinned-end-seams-project-before-pooling.md) motivate separating the incidence partition from orienting its transfer pairs.

## Joint carry upper bounds

A greedy decision tree selecting the most even available split gives **16** queries for the 5,760 full states and **13** for the 720 punctured states. The two worst-case costs are therefore in {15,16} and {12,13}. The fixed owner-only assignment decoder and the mixed parity-plus-carry strategy are different read models. Replay (lexicographic query order breaks ties):

```js
function run(partial){let A=[];for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let c=0;c<6;c++)for(let d=c+1;d<6;d++){if(new Set([a,b,c,d]).size<4)continue;A.push([[a,b],[c,d],[0,1,2,3,4,5].filter(x=>![a,b,c,d].includes(x))]);}
const m=partial?[5,10]:[5,6,9,10],st=[];for(const a of A)for(const x of m)for(const y of m)for(const z of m)st.push([a,[x,y,z]]);
const phi=[0,2,3,1],Q=[];const add=(meta,pred)=>Q.push([meta,Uint8Array.from(st,pred)]);
for(let u=0;u<6;u++)for(let v=u+1;v<6;v++){for(let g=0;g<3;g++)add([u,v,g],([A])=>A[g].includes(u)&&A[g].includes(v));for(let i=0;i<4;i++)for(let j=0;j<4;j++){if(partial&&j===phi[i])continue;const T=[i,j,i^j];add([u,v,i,j],([A,B])=>{const S=[0,1,2].map(g=>A[g][(B[g]>>T[g])&1]);return S.includes(u)&&S.includes(v)})}}

let depth=0,leaves=0;
function rec(S,d){
  if(S.length===1){depth=Math.max(depth,d);leaves++;return;}
  let best=0,V;
  for(const [,q] of Q){
    let n=0;for(const i of S)n+=q[i];
    const g=Math.min(n,S.length-n);
    if(g>best){best=g;V=q;if(g===Math.floor(S.length/2))break;}
  }
  if(!V)throw Error("indistinguishable");
  const yes=[],no=[];for(const i of S)(V[i]?yes:no).push(i);
  rec(yes,d+1);rec(no,d+1);
}
rec(st.map((_,i)=>i),0);return [leaves,depth];}
if(String(run(false))!=="5760,16"||String(run(true))!=="720,13")throw Error("depth");
```
