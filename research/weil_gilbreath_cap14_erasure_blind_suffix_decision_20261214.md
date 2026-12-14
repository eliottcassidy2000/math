# One erasure-blind checksum bit for the capped suffix decision

The [shape-recovery result](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md) needs six distinct raw bit taps at 58 labels and is impossible at 57 labels (deepest retained windows). Replace the output by [the suffix diagnostic](https://github.com/eliottcassidy2000/abstract-structures/blob/08c4e44496c11a8bd1d552f4171dfeeb0ab80a8d/cards/marked-ray-escape/gilbreath-cap14-suffix-hazard-noisy-taps.md): the successor decision and the earlier hot-address set, computed by folding only the displayed suffix. The exact costs become **three distinct taps at 58 labels and six at 57**, even when the same one-bit checksum must work for all erasure indices. This does not transport to the full old edge.

We retain the trusted Rule 90 block and one checksum bit. The acquisition layer drops the identified lost tap and passes the remaining bits in their original order. The checksum receives that shorter word, not the index; the decoder is allowed to know the lost index. Under this convention the union of the projected collision graphs must be bipartite and loopless. Vertices are compacted bit words; for each erased index add the edges between projections of the pairs that require different diagnostic outputs but have identical trusted blocks. A bipartite coloring is precisely a common checksum. The decoder can use the index when combining that bit with the trusted block. For the lower bounds we allow separate colorings, making the impossibility stronger.

## Exact finite cases

Use zero-based physical tap 3i+b for bit b of half-gap i.

- **58 labels**, depth 44, offset 3, width 7. There are six conflicting pairs. The only tap that separates all six is 84; a two-tap bank would require two such taps, because deletion leaves just one. Use 43,84,127 instead. Before erasure the endpoints of every conflicting pair are 111 and either 001 or 100 (in either order). After any erasure, the same AND of the remaining two bits gives opposite outputs. This AND is insensitive to the erased index.
- **57 labels**, depth 44, offset 1, width 10. There are twelve conflicting pairs for the combined diagnostic. Two of them have full difference supports {0,1} and {165,166}, forcing those four taps. Every attempt to add just one more tap fails bipartiteness or has a loop for at least one erasure, even with erasure-specific checksum functions. For six taps take 0,1,54,144,165,166. Read the five surviving bits left-to-right as a binary integer. Return 1 exactly on {8,9,11,12,14,16,18,19,21,23,24,26,29,30,31}. This colors the union of all six projected graphs.

The single-bit shape collision obstruction at 57 labels disappears because those shape pairs do not change the requested diagnostic. Whole-gap erasure is a different channel. The proof uses capped admissible shapes, not occurrences at particular prime starts.

Three retained mechanisms: [named erasure masks on Pascal lanes](https://github.com/eliottcassidy2000/math/blob/814c7cb560770ae3d05eab820f8f4e75d575e5b4/research/heraclitus_gilbreath_three_erasure_pascal_radius20_20261214.md) specify the physical fault; [marked Chan–Pak compression](https://github.com/eliottcassidy2000/math/blob/f243af84daff6676dfc5d5ee77df579fefb26eef/05-knowledge/results/chan_pak_geometric_recoloring_kernel_full_hilbert_series_20261210.md) distinguishes the retained observer from the source object; [Reed–Muller on the tiling cube](https://github.com/eliottcassidy2000/math/blob/f243af84daff6676dfc5d5ee77df579fefb26eef/07-reflections/reed-muller-on-the-tiling-cube.md) motivates the contrast between the two-bit quadratic checksum and an exhaustive truth-table coloring.

## Replay

Prepend only shapes() and its prime table from the [shape enumerator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js) and haz() from the [suffix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/08c4e44496c11a8bd1d552f4171dfeeb0ab80a8d/cards/marked-ray-escape/gilbreath-cap14-suffix-hazard-noisy-taps.md); omit their top-level tests. Then run:

```js
const S=shapes(), must=x=>{if(!x)throw Error('failed')};
function test(n,w,d,j){
 const {G,R,pairs}=haz(S,n,w,d,j);
 const X=G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]));
 const E=pairs.filter(([a,b])=>R[a][0]!==R[b][0]||R[a][1]!==R[b][1]);
 const D=E.map(([a,b])=>X[a].flatMap((x,p)=>x===X[b][p]?[]:[p]));
 const inds=X[0].map((_,i)=>i);
 function edges(T,e){const U=T.filter((_,i)=>i!==e);
  const key=i=>U.reduce((m,p)=>2*m+X[i][p],0);
  return E.map(([a,b])=>[key(a),key(b)]);
 }
 function bip(H){const A=new Map(),C=new Map();
  for(const [a,b] of H){if(a===b)return false;if(!A.has(a))A.set(a,[]);
   if(!A.has(b))A.set(b,[]);A.get(a).push(b);A.get(b).push(a);}
  for(const a of A.keys())if(!C.has(a)){C.set(a,0);const q=[a];
   for(const x of q)for(const y of A.get(x))if(!C.has(y)){
    C.set(y,1-C.get(x));q.push(y);
   }else if(C.get(y)===C.get(x))return false;}
  return true;
 }
 if(n===58){must(E.length===6&&inds.filter(p=>D.every(r=>r.includes(p))).join()==='84');
  const T=[43,84,127];must(T.every((_,i)=>edges(T,i).every(([a,b])=>(a===3)!==(b===3))));}
 else {must(E.length===12&&D.some(r=>r.join()==='0,1')&&D.some(r=>r.join()==='165,166'));
  const F=[0,1,165,166];for(const p of inds.filter(p=>!F.includes(p))){
   const T=[...F,p];must(T.some((_,i)=>!bip(edges(T,i))));}
  const T=[0,1,54,144,165,166], c=new Set([8,9,11,12,14,16,18,19,21,23,24,26,29,30,31]);
  must(T.every((_,i)=>edges(T,i).every(([a,b])=>c.has(a)!==c.has(b))));}
}
test(57,10,44,1);test(58,7,44,3);
```
