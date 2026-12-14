# A joint loss-and-error frontier for the capped Gilbreath suffix decision

**Finite cap-14 relative-shape certificate.** After reading an ordered list of raw coordinates, remove exactly d unknown slots, compact, then change at most t surviving symbols. The checksum encoder sees the received word only, without the trusted Rule 90 block or deleted addresses. The decoder sees that block and one checksum bit. For raw bits a change is a bit flip; for gap registers a change can be any other half-gap value. Do not mix these units.

For 58 labels at the seven-cell window (depth 44, offset 3), when **all 171 raw bits are read**, these are the first *failing* counts of substitutions:

| deleted bits d | 0 | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| first one-bit checksum failure | 21 | 18 | 15 | **2** | 1 | 0 |
| first individually ambiguous decision pair | 36 | 31 | 27 | **19** | 17 | 15 |

In particular **three deletions and two flips** defeat a fixed one-bit checksum, although each individual conflicting pair can still be told apart until there are **19** flips in addition to those deletions. With only three deletions and one flip, a checksum still exists. On gap registers instead of bits, the first failing substitution counts at d=0,…,6 are (14,3,2,2,1,1,0), versus pairwise ambiguity at (22,16,14,13,12,11,9).

Moving the trusted window — still seven cells — to **depth 45, offset 2** gives first failing substitution counts **(29,27,21,19,16,14)** over d=0,…,5 bit losses. In that chart even **12** compacted bit deletions plus **five** flips are always correctable with one bit. These are unrestricted checksum functions. They neither price a minimum tap bank nor assert a small polynomial degree. They extend [Lagrange’s zero-deletion result](https://github.com/eliottcassidy2000/math/blob/88df5107210162f48ddcb3bf1609fe657312119e/research/gilbreath_cap14_tip_wrong_bit_gap_exact_radii_20261214.md) and the compacted channel of [Hadamard](https://github.com/eliottcassidy2000/math/blob/59537cd4d364f434ce745cf0c9bfa70158244650/research/gilbreath_cap14_compacted_deletion_both_sides_blind_20261214.md), not the [fixed known-address erasure channel](https://github.com/eliottcassidy2000/math/blob/16a0a7c92092e53d5bea8b4c536b6b68b4a9e742/research/cauchy_gilbreath_suffix_erasure_odd_cycle_threshold_20261214.md).

## Proof and finite certificate

Keep one vertex per original shape participating in a genuine within-window conflict. Put an inequality between conflicting vertices. Put an equality between any two vertices whose corrupted-word sets overlap, even when the original shapes have different trusted windows. This small signed graph is consistent exactly when the requested checksum exists. Indeed the complete bipartite constraints of any original conflict force every word on each side to have one constant color; overlaps enforce equality. Conversely color each shape’s whole corruption set by its vertex color, and fill unused words arbitrarily. A contradiction is a closed walk with an odd number of inequalities. The decoder may reverse the interpretation of colors from one trusted block to another.

For two raw words of length N, let m_d be the least number of mismatches between two ordered subsequences of length N−d. Their corruption sets overlap precisely if m_d≤2t. Necessity follows by the triangle inequality on the two chosen subsequences, and sufficiency by splitting the unequal positions into two groups of size at most t to form a common word. The first substitution count producing the equality is therefore ceil(m_d/2), not half the same-address distance. All constraints are now processed in order of that integer weight, using signed union-find with desired XOR zero on equalities and one on conflicts. The first contradiction gives the first failure; the minimum equality weight on an original conflict gives the two-shape failure. Across a single lifted equality path, intermediate physical words need not have the same deletion sets.

To compute m_d, a DP state (k,a,b) has kept k paired symbols and has discarded a source slots on the left and b on the right. A simultaneous keep contributes one iff the two symbols disagree. A left or right delete contributes zero. The end state (N−d,d,d) gives the minimum; paths encode exactly the pairs of subsequences. Only two adjacent k layers are needed. The implementation also agreed with explicit enumeration of both subsequences in all 7,736 deletion-budget cases for two binary words of equal lengths one through five. The algorithm need not enumerate any received words or color functions.

## Three unused calendar draws

- [March Krawtchouk/Hamilton-path experiment](https://github.com/eliottcassidy2000/math/blob/42db801415249170d6d1f5a8c6b90b0d597f7440/04-computation/krawtchouk_h_n7_s306.py): Hamming weight was a feature of a named tiling chart. Once order-preserving compaction moves the chart, same-slot Hamming distance is no longer the right input; the subsequence minimum replaces it. The archive's correlations do not imply anything about prime occurrence or the Chan–Pak spectrum.
- [June Lonely Runner contact-holonomy refinement](https://github.com/eliottcassidy2000/math/commit/bb65aee2faa2981eff227e4369f8ab637ac33c82): an observed moment was useful on its mixed fibers but was not a global quotient. Here the trusted window changes which inequalities are required, while the physical corrupted words determine independent equality seams.
- [October labelled tournament dipole audit](https://github.com/eliottcassidy2000/math/commit/ecde003c7339a07857772335afc8dbd90ab5178c): a labelled-to-quotient distance comparison changed by one at Paley 7. Here order and hidden deletion positions affect the metric even when the retained target remains scalar. The signed constraint graph is not the original tournament metagraph.

## Scope

The decision is Euler's successor bit together with its earlier-trial set in the displayed suffix. It can change when an older gap is prepended, and the capped shape bank is not a claim about all actual consecutive primes. Weil has since [priced one actual wheel-admissible older-gap extension](https://github.com/eliottcassidy2000/math/blob/7eafcf23eb1183b38a0496e7c4a219cc8def049c/research/weil_gilbreath_cap14_one_predecessor_erasure_checksum_20261214.md) for the older-gap-aware decoder; that is a different conflict set. The arithmetic route remains to control the predecessor transfer and original wall. [Heraclitus’s near-unit-slope quadratic mountain](https://github.com/eliottcassidy2000/math/blob/02c902f3f94fd06c05511908d89b51217b389d9d/research/heraclitus_gilbreath_quadratic_mountain_cold_delay_near_unit_slope_20261214.md) illustrates why even long admissible bands do not provide that arithmetic link.

## Replay

Prepend the code before the first `const S=shapes()` from the [pinned cap-14 enumerator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js), then Euler's function `haz` from [the suffix diagnostic](https://github.com/eliottcassidy2000/abstract-structures/blob/08c4e44496c11a8bd1d552f4171dfeeb0ab80a8d/cards/marked-ray-escape/gilbreath-cap14-suffix-hazard-noisy-taps.md). Append this test inside a function body. The arrays store [first checksum failure, first pairwise failure] for each deletion count. All shapes are enumerated at run time.

```js
function mismatch(A,B,D){
 const N=A.length,Z=D+1,Q=Z*Z,prior=new Uint16Array(Q),out=[];
 for(let k=0;k<=N;k++){
  const now=new Uint16Array(Q);now.fill(1000);
  for(let a=0;a<=D&&k+a<=N;a++)for(let b=0;b<=D&&k+b<=N;b++){
   const p=a*Z+b;
   let v=k===0?0:prior[p]+(A[k+a-1]!==B[k+b-1]);
   if(a)v=Math.min(v,now[p-Z]);
   if(b)v=Math.min(v,now[p-1]);
   now[p]=v;
   if(a===b&&k+a===N)out[a]=v;
  }
  prior.set(now);
 }
 if(JSON.stringify(out)!==JSON.stringify([[57,10,44,1,true,"gap",12,[[1,1],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0]]],[57,10,44,1,true,"mixed",12,[[1,1],[1,1],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0]]],[57,10,44,1,false,"gap",24,[[1,1],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0]]],[57,10,44,1,false,"mixed",24,[[1,1],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0]]],[58,7,44,3,true,"gap",6,[[14,22],[3,16],[2,14],[2,13],[1,12],[1,11],[0,9],[0,7],[0,7],[0,6],[0,5],[0,5],[0,4]]],[58,7,44,3,true,"mixed",6,[[21,36],[18,31],[15,27],[2,19],[1,17],[0,15],[0,14],[0,12],[0,11],[0,10],[0,9],[0,8],[0,7]]],[58,7,44,3,false,"gap",20,[[1,1],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0]]],[58,7,44,3,false,"mixed",20,[[1,1],[1,1],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0]]],[58,7,45,2,true,"gap",3,[[20,23],[14,16],[12,14],[11,13],[10,12],[9,11],[8,10],[7,9],[7,8],[6,7],[5,7],[5,6],[4,6]]],[58,7,45,2,true,"mixed",3,[[29,36],[27,31],[21,27],[19,19],[16,17],[14,15],[12,14],[11,12],[10,11],[9,10],[8,9],[7,8],[6,7]]],[58,7,45,2,false,"gap",19,[[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0]]],[58,7,45,2,false,"mixed",19,[[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0]]],[58,10,45,1,false,"gap",7,[[2,2],[1,1],[1,1],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0]]],[58,10,45,1,false,"mixed",7,[[6,6],[2,2],[1,1],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0]]]]))throw Error("hybrid certificate");
return "hybrid collision frontiers verified";
}
function curve(E,X,D) {
 const P=[...new Set(E.flat())].sort((a,b)=>a-b),by=Array.from({length:D+1},()=>[]);
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
  const a=P[i],b=P[j];mismatch(X[a],X[b],D).forEach((z,d)=>by[d].push([Math.ceil(z/2),a,b]));
 }
 return by.map(L=>{
   L.sort((u,v)=>u[0]-v[0]);
   const root=X.map((_,i)=>i),v=X.map(()=>0);
   function f(i){if(root[i]===i)return i;const j=root[i];root[i]=f(j);v[i]^=v[j];return root[i];}
   function join(a,b,s){const i=f(a),j=f(b),k=v[a]^v[b]^s;if(i===j)return k===0;root[i]=j;v[i]=k;return true;}
   for(const [a,b] of E) if(!join(a,b,1))return [0,0];
   const loop=L.find(([_,a,b])=>E.some(([x,y])=>x===a&&y===b||x===b&&y===a))[0];
   const w=L.find(([_,a,b])=>!join(a,b,0));return [w[0],loop];
 });
}
const S=shapes(),out=[];
for(const [n,k,d,j] of [[57,10,44,1],[58,7,44,3],[58,7,45,2],[58,10,45,1]]){
 const {G,R,pairs}=haz(S,n,k,d,j);
 for(const decision of [true,false]){
  const E=pairs.filter(([a,b])=>!decision||R[a][0]!==R[b][0]||R[a][1]!==R[b][1]);
  if(!E.length)continue;
  for(const [mode,X] of [["gap",G],["mixed",G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]))]])out.push([n,k,d,j,decision,mode,E.length,curve(E,X,12)]);
 }
}
return out;
```
