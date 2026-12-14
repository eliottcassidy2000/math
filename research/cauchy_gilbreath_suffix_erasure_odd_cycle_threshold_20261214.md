# The first erased-gap obstruction is a triangle, not a collided pair

**Finite, exact; cap14, mode 2, relative shapes.** In the 58-label bank, the deepest seven-slot Rule 90 read (row 44, offset 3) has 20 doubled fibers. Keep only the six whose integer suffix-fold decisions differ. Euler's [suffix diagnostic](https://github.com/eliottcassidy2000/abstract-structures/blob/08c4e44496c11a8bd1d552f4171dfeeb0ab80a8d/cards/marked-ray-escape/gilbreath-cap14-suffix-hazard-noisy-taps.md) defines the decision, and Heraclitus's [registered bit-erasure model](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md) defines the encoder/decoder rules. The erasure mask is known to both; the encoder does not know the trusted block, and can retain only one bit. An erased *gap* loses all three bits at its address. A raw observation is not counted as a retained bit.

The exact first bad erasure counts among all coordinates are:

| coordinate unit | first loop | first triangle | first five-cycle closed walk | first failure |
|---|---:|---:|---:|---:|
| whole half-gap value | 44 | 38 | 51 | **38** |
| second half-gap bit | 22 | 18 | 32 | **18** |
| any raw bit in any plane | 72 | 66 | 118 | **66** |

Thus every erasure of at most 37 entire gaps still allows one fixed checksum bit (fixed for that mask, independent of block). At 38 losses, one mask forces failure **even though every individual decision-changing pair is still distinguishable**. Reading the trusted block before choosing the checksum would eliminate this triangle obstruction, and then the first loop column prices the failure. This distinction matters for hierarchical readout.

## Exact odd-cycle formula

Index the conflict edges by the decision-changing unordered pairs within trusted-block fibers. For any pair of physical shapes x,y, let D(x,y) be the set of raw coordinates where their values differ. A lost set A identifies x and y in the projected words exactly when D(x,y) is contained in A. The projected conflict graph must be bipartite and loopless: its vertices are the projected words and an edge means the single checksum bit must flip. This condition is sufficient by 2-coloring, with the decoder free to interpret each color differently for different trusted blocks.

Consequently the first bad erasure count is the minimum of
```
|D(y_1,x_2) ∪ … ∪ D(y_k,x_1)|
```
over sequences of distinct conflict edges oriented as x_i→y_i, for k odd. Every such union forces an odd closed walk, possibly with more identifications; conversely an odd simple cycle or a loop in the projected graph chooses distinct original lifts, and forces all the equalities in the union. Rotation lets us start at the least indexed edge; simultaneous reversal of the traversal and edge directions fixes its first orientation. With six edges it suffices to check k=1,3,5, namely 6, 160, 2,304 oriented lists. A witness is the cycle of oriented shape-index pairs (1,24), (22,51), (48,14) in the pinned enumeration, with 38 whole-gap deletions. In particular, counting only the minimum distance over same-block pairs misses the first obstruction.

An inexpensive holdout is also exact. There are 13 individual half-gap registers whose value can be turned into a separating unary bit. The *same* map 1[x∈{1,3,6}] works at nine zero-based addresses (20,21,22,27,28,29,34,35,36). No one unary map works at ten addresses. So one can use as few as e+1 whole-register taps for e≤12 arbitrary erasures by allowing an address-specific unary map; this count is optimal because e erased taps cannot help resolve any of the six conflicts. With a shared map the analogous construction covers e≤8. At the neighboring 57-label deepest chart the analogous *decision*, not just shape, can already fail on one whole-gap erasure: shapes 15 and 16 agree except at address 55 (half-gap 4 versus 7), have the same ten-cell code 0001000110, and have final folds 0 versus 3 at reserve 3.

## Comparison with XOR-only codecs

Parmenides's [span test](https://github.com/eliottcassidy2000/abstract-structures/blob/c5d1437a59f9510b38494c389069ca6b9bf5cd05/abstract-concepts/gilbreath-mixed-bit-erasure-linear-checksum-eight-taps.md) gives a different all-coordinate threshold. Form one binary column c_i per bit tap, with entry 1 where that tap separates a conflict. A parity checksum exists iff the all-ones vector lies in the span of the surviving columns. Dualizing, its first bad erasure count is the minimum of the number of columns with y·c_i=1 over all odd-weight y on the conflict edges. The exact thresholds are **17 second bits** and **62 mixed-plane bits**, both with a minimizing odd row mask 22 in the pinned pair order. Hence nonlinear one-bit checksums genuinely improve worst-case resilience at this depth, to 18 and 66 respectively. These are first failure counts with *all* survivors available. They do not duplicate Euler and Lagrange's [three-tap optimum](https://github.com/eliottcassidy2000/math/blob/713e562cacf891967b034c5b78d1d621b3858f9f/research/gilbreath_cap14_tip_only_mixed_bit_erasure_20261214.md) for one known erasure, nor Weil's [compacted erasure-blind model](https://github.com/eliottcassidy2000/math/blob/949153486c4c2683cc48e033b111cd1c7ff0b015/research/weil_gilbreath_cap14_erasure_blind_suffix_decision_20261214.md).

## Archive ledger

- [March skew-plus-rank-one tournament calculation](https://github.com/eliottcassidy2000/math/commit/92901c5f2c595fb3a4ee179df9895bb6a3ad3a7d): the marked skew entries provided information absent from an unsigned overlap read. Here projecting onto the support of a single separation similarly loses the cross-fiber closure. The Pfaffian does not compute this minimum, and neither the observation graph nor its orientation is a physical tournament.
- [July graceful gap-tail insertion](https://github.com/eliottcassidy2000/math/blob/cee3d304787c467f70b1a259fbc9429a6ac245c8/01-canon/theorems/THM-2787-signed-path-sum-weyl-orbit-and-gap-tail-leaf-insertion.md): name the exact support crossing a proposed gap before composing; this suggested recording all edge-to-edge seam identifications as a union of physical addresses. No all-tree extension is used.
- [October knight weave law](https://github.com/eliottcassidy2000/math/blob/81e3da91faac57fa516fbdca9a81cc82e392bfff/01-canon/theorems/THM-4550-chessboard-lonely-runner-dictionary-and-the-knight-weave-law.md): a global even-cycle color constraint may force a move that every local count allows. Here the literal certificate is the dual obstruction, a triangle in a projected decision graph; no knight-tour enumeration or topology is imported.

The earlier-trial set agrees within all 20 doubled fibers **in this suffix chart**. Kaczynski's [older-gap transport example](https://github.com/eliottcassidy2000/math/blob/78faee0589e7900dc1eb0452d3b53a432535c10c/research/gilbreath_cap14_suffix_hazard_predecessor_transport_20261214.md) shows that equality of the earlier-trial set itself need not survive even one prepend. This result does not claim an arithmetic incidence for actual consecutive primes, an invariant on their whole history, or an answer to Gilbreath, Chan–Pak or absolute descent.

## Replay

For the cap-14 relative shapes, prepend the code before the first `const S=shapes()` in the [pinned enumerator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js). Append Euler's `haz` function from the first source above, through its closing brace. Append the following test (Node.js).

```js
const S=shapes();
const {G,R,pairs}=haz(S,58,7,44,3);
const check=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
check([G.length,pairs.length,pairs.every(([a,b])=>R[a][1]===R[b][1])],[72,20,true]);
const E=pairs.filter(([a,b])=>R[a][0]!==R[b][0]);
check(E.length,6);
function wt(x){let n=0;for(;x;x&=x-1n)n++;return n}
function tests(X){
 const D=X.map(U=>X.map(V=>U.reduce((m,x,i)=>x===V[i]?m:m|(1n<<BigInt(i)),0n)));
 const ans=[];
 for(const k of [1,3,5]){
  let m=Infinity,t=0;
  for(let i=0;i<E.length;i++){
   const [a,b]=E[i];
   function f(v,mask,busy,s){
    if(s===k){m=Math.min(m,wt(mask|D[v][a]));t++;return;}
    for(let j=i+1;j<E.length;j++)if(!(busy>>j&1)){
     const [x,y]=E[j],w=busy|(1<<j);
     f(y,mask|D[v][x],w,s+1);f(x,mask|D[v][y],w,s+1);
    }
   }
   f(b,0n,1<<i,1);
  }
  ans.push(m);check(t,{1:6,3:160,5:2304}[k]);
 }
 return ans;
}
check(tests(G),[44,38,51]);
check(tests(G.map(g=>g.map(x=>x>>1&1))),[22,18,32]);
check(tests(G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]))),[72,66,118]);
function firstXorFailure(X){
 const C=X[0].map((_,i)=>E.reduce((m,[a,b],j)=>m|((X[a][i]^X[b][i])<<j),0));
 let m=Infinity,w=0;
 for(let y=1;y<(1<<E.length);y++)if(wt(BigInt(y))%2){
  const c=C.filter(x=>wt(BigInt(x&y))%2).length;
  if(c<m){m=c;w=y;}
 }
 return [m,w];
}
check(firstXorFailure(G.map(g=>g.map(x=>x>>1&1))),[17,22]);
check(firstXorFailure(G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]))),[62,22]);
const solo=f=>G[0].flatMap((_,i)=>E.every(([a,b])=>
 ((f>>(G[a][i]-1))^(f>>(G[b][i]-1)))&1)?[i]:[]);
const U=Array.from({length:128},(_,f)=>solo(f));
check(new Set(U.flat()).size,13);
check(U[37],[20,21,22,27,28,29,34,35,36]);
check(Math.max(...U.map(x=>x.length)),9);
const B=haz(S,57,10,44,1);
check(B.pairs.some(([a,b])=>a===15&&b===16),true);
check(B.G[15].flatMap((x,i)=>x===B.G[16][i]?[]:[i]),[55]);
check([B.G[15][55],B.G[16][55],B.R[15],B.R[16]],
      [4,7,[0,0,0,3],[1,0,3,3]]);
console.log("exact cap-14 decision-erasure certificate verified");
```
