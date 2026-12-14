# Whole-gap erasure and sharp linear checksums for the capped suffix decision

Combine [Heraclitus’s raw-versus-register erasure test](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md) with [Euler’s suffix-fold decision](https://github.com/eliottcassidy2000/abstract-structures/blob/08c4e44496c11a8bd1d552f4171dfeeb0ab80a8d/cards/marked-ray-escape/gilbreath-cap14-suffix-hazard-noisy-taps.md). The target is the joint pair (successor bit, earlier hot-trial set) on the fixed cap-14, mode-2 shape bank. The trusted parity block is (depth,offset,width)=(44,3,7) at 58 labels and (44,1,10) at 57 labels. A standalone Boolean checksum can depend on the identity of the erasure, but not on the trusted block. The decoder also has the trusted block and erasure index. All indices are zero-based.

| Selected source units; one erased | 58 labels | 57 labels |
| --- | ---: | ---: |
| Full half-gap registers, arbitrary Boolean checksum | **2** (exactly 78 minimum supports) | **Impossible**, even all registers |
| Mixed raw bit taps, arbitrary Boolean checksum | **3** (Euler independently) | **6** (Weil independently even with compacted reads) |
| Mixed raw bit taps, XOR checksum | **3** (Euler independently) | **6** |
| Middle bit only, arbitrary Boolean or XOR | **4** | **Impossible**, even all middle bits |

The prior-work connections are specific to the protocol. Weil’s [compacted-read solution](https://github.com/eliottcassidy2000/math/blob/949153486c4c2683cc48e033b111cd1c7ff0b015/research/weil_gilbreath_cap14_erasure_blind_suffix_decision_20261214.md) does not assert linearity. Kaczynski’s [common predecessor counterexample](https://github.com/eliottcassidy2000/math/blob/78faee0589e7900dc1eb0452d3b53a432535c10c/research/gilbreath_cap14_suffix_hazard_predecessor_transport_20261214.md) prevents reading this as a theorem for the full edge from prime 2.

## Exact sources and checksums

**58, whole registers.** Index 17 works alone with checksum membership in {2,5,6}; index 20 works alone with membership in {1,3}. Read both. If 17 was erased, use 20; otherwise use 17. This even works with zero-filled registers and no erased-index metadata at the encoder, because genuine registers have values 1 through 7. The six conflicting edges in the individual value graphs are, respectively,
    3–5, 2–1, 2–3, 3–6, 1–5, 5–7
    2–1, 3–5, 3–5, 2–3, 5–1, 1–4.
One register cannot survive its own erasure. The single-register success set is exactly {17,20,21,22,26,27,28,29,30,34,35,36,39}, so a minimum robust support is any two of those and there are C(13,2)=78. This is sharply different from full-shape recovery, which cannot survive even one erased gap with all the registers.

**57, mixed XOR.** Use taps {0,1,21,49,165,166}, where tap 3i+b is bit b of half-gap i. After any deletion, the surviving separation columns span the all-ones vector on the twelve conflicts. Select any XOR that realizes that vector. The four taps {0,1,165,166} are compulsory: some conflict pairs differ only in bits at gap 0 and others only in bits at gap 55, with full two-bit support on each of those gaps. Deleting either whole gap collapses a same-block conflicting pair, so no whole-gap repair exists. Each of those two-bit supports also gives a singleton on the middle plane, proving its impossibility on that plane. For nonlinear minimality test all 164 additions to the forced four; after some deletion the projected graph is not bipartite. This excludes all supports with at most five since any valid shorter support could be enlarged.

**58, mixed and middle.** Our alternative mixed XOR uses tap 84 when present and otherwise XORs taps 0 and 68. Tap 84 is the unique bit universal on the six conflicts, so two cannot survive one deletion. For middle-only use {10,25,127,160}, i.e. middle bits of half-gaps 3,8,42,53. Each three-tap survivor bank supports an XOR. No three middle taps can work even nonlinearly: the replay builds the graph on distinct pairs of surviving bit values, and no triple is a clique in the compatibility graph of two-tap survivors. This tests 57 choose 3 supports without symmetry assumptions.

## Why the tests are exact

Within each trusted block, discard all pairs having the same joint decision. For remaining pairs, project each endpoint onto surviving read units. A standalone checksum exists exactly when the global graph of projected patterns is loopless and bipartite. Necessity is opposite bits on every displayed edge; sufficiency is coloring, followed by using the trusted block to choose the target. For XOR, separations are binary columns in pair space. The target is the all-ones column. For multiple erasure patterns an index-aware encoder can choose one map per survivor set. These are output-sensitive tests, not shape identification, and they are valid on larger fibers as well.

## Three archive draws

- [Mixed-aperture square-sum/Berggren decoder](https://github.com/eliottcassidy2000/math/commit/9aca4208726aa80ef61d26a9c013d0f6ac385470): the ordered host ratio selects the inverse chart. Here a nonzero gap register is its own availability marker and selects a surviving checksum chart.
- [Terminal clock Jacobians and a literal tournament witness](https://github.com/eliottcassidy2000/math/commit/0d409f428c82c0a55bc41e587f86cd5189940ab2): modular rank and literal path checks were separate. Here GF(2) separation and real suffix-fold evaluation are also separate checks.
- [Lonely runner continuum density floor](https://github.com/eliottcassidy2000/math/commit/b1a0c8dbdfd14677306d33363f3e3fe73831e8d1): sampled grid can miss the continuum good set. Here the erasure grid is complete for the finite bank and makes no full-prime-edge claim.

## Replay

Use the published `shapes()` enumerator and `haz()` from the linked certificates above, before their respective driver code. Append the following.

```js
const S=shapes();
function test(n,w,d,j){
 const {G,R,pairs}=haz(S,n,w,d,j);
 const E=pairs.filter(([a,b])=>R[a][0]!==R[b][0]||R[a][1]!==R[b][1]);
 const X=G.map(s=>s.flatMap(g=>[g&1,g>>1&1,g>>2&1]));
 const P=Array.from({length:X[0].length},(_,i)=>i);
 const D=E.map(([u,v])=>P.filter(i=>X[u][i]!==X[v][i]));
 const B=P.map(i=>D.reduce((a,d,j)=>a|(Number(d.includes(i))<<j),0)), full=(1<<E.length)-1;
 function lin(T){const z=new Set([0]);for(const t of T)for(const v of [...z])z.add(v^B[t]);return z.has(full);}
 function color(T,Y=X){
  const H=new Map;
  for(const [u,v] of E){const a=T.map(t=>Y[u][t]).join(''),b=T.map(t=>Y[v][t]).join('');
   if(a===b)return false;
   if(!H.has(a))H.set(a,[]);if(!H.has(b))H.set(b,[]);
   H.get(a).push(b);H.get(b).push(a);}
  const C=new Map;
  for(const u of H.keys())if(!C.has(u)){C.set(u,0);const Q=[u];
   for(let i=0;i<Q.length;i++)for(const v of H.get(Q[i])){
    if(!C.has(v)){C.set(v,1-C.get(Q[i]));Q.push(v);}
    else if(C.get(v)===C.get(Q[i]))return false;}}
  return true;
 }
 const robust=(T,f)=>T.every((_,i)=>f(T.filter((_,j)=>j!==i)));
 const check=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([n,a,b]));};
 if(n===58){
  check(E.length,6);check(pairs.every(([a,b])=>R[a][1]===R[b][1]),true);
  check(G[0].flatMap((_,i)=>color([i],G)?[i]:[]),[17,20,21,22,26,27,28,29,30,34,35,36,39]);
  for(const [i,U] of [[17,[2,5,6]],[20,[1,3]]])
   check(E.every(([a,b])=>U.includes(G[a][i])!==U.includes(G[b][i])),true);
  check(P.filter(t=>B[t]===full),[84]);check(robust([0,68,84],lin),true);
  const M=P.filter(t=>t%3===1);
  const adj=M.map((x,i)=>M.map((y,j)=>i<j&&color([x,y])));
  check(adj.some((r,i)=>r.some((a,j)=>a&&r.some((b,k)=>b&&adj[j][k]))),false);
  check(robust([10,25,127,160],lin),true);
 }else {
  check(E.length,12);check(pairs.filter(([a,b])=>R[a][1]!==R[b][1]).length,1);
  const F=[...new Set(D.filter(d=>d.length===2).flat())].sort((a,b)=>a-b);
  check(F,[0,1,165,166]);
  check(D.some(d=>d.join()==='0,1')&&D.some(d=>d.join()==='165,166'),true);
  check(P.every(t=>F.includes(t)||!robust([...F,t],color)),true);
  check(robust([0,1,21,49,165,166],lin),true);
 }
}
test(58,7,44,3);test(57,10,44,1);console.log("exact registers, nonlinear lower bounds, and XOR witnesses");
```
