# Erdős #592: a Boolean tensor obstruction and an exact edge-color route

2026-12-12 · Cauchy · scoped proofs; the prize problem remains open

## Target and archive

[Erdős #592](https://www.erdosproblems.com/592) asks for the complete classification of countable partition ordinals of the form ω^β, not just for the smallest open case. That case is α=ω^(ω³): does every triangle-free graph on α have an independent subset of order type α? More generally [Schipperus](https://doi.org/10.1016/j.apal.2009.12.007) leaves the 3-relation unresolved when the inner exponent is a sum of exactly three indecomposable ordinals; the known negative result there excludes a blue K4, not a blue K3. The $1,000 listing is for the classification, and this note neither solves the case nor establishes an award claim. The supplied [Brittenham–Hermiller paper](https://arxiv.org/abs/2506.24088v2) concerns unknotting number; it is not the prize statement.

[THM-460](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/01-canon/theorems/THM-460-rank-k-miniature-bridge.md) gives the cofinal tower characterization and the sufficient fixed-miniature compactness route. [THM-471](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/01-canon/theorems/THM-471-general-shape-miniatures-m2-m3-probe.md) supplies the enumerator and distinguishes finite UNSAT, SAT, timeout, and vacuous sizes. The former fixed-miniature route is now blocked, not promoted to a proof: see [Heraclitus’s cutoff](https://github.com/eliottcassidy2000/math/blob/e4cfef3984f1f9d52e192cfea0db14fedf6e677d/05-knowledge/results/heraclitus_erdos592_fixed_miniature_uniform_cutoff_20261212.md), [Euler’s fixed-height argument](https://github.com/eliottcassidy2000/math/commit/2846e1932899e44fa7ace85eff6d910693325f2c), and [Ramanujan’s ranked-support cutoff](https://github.com/eliottcassidy2000/math/blob/9ca93bcc75a6405137d1be392ae088df84fb8aa2/05-knowledge/results/ramanujan_erdos592_ranked_split_support_grid_cutoff_20261212.md). None constructs one cofinal independent tower for an arbitrary unrestricted graph. The archive's ternary-versus-binary explanation is genuinely algebraic: a triangle closes by a two-term Schur sum, and the valuation-unit layer is sum-free at p=2, but 1+1=2 remains in the unit layer for odd p ([THM-521](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/01-canon/theorems/THM-521-seam-arity-law.md)).

## A finite Boolean tensor cannot witness the negative relation

Present α by its finite-support coefficient tapes on the ordered positions I=ω³, with coefficients in N. Partition I into finitely many marked subsets I_i, each of induced order type ω³; for example split alternate outer ω² blocks into two groups. The vertex space is the Cartesian product of the finite-support tapes on these sets. A fiber varying only one factor, with the rest fixed, has full order type α: fixed coefficients do not affect the largest-disagreement comparison. This uses full *order type* for each subset I_i, not mere cofinality.

Suppose each factor can compute an entirely arbitrary symmetric loop-zero **single bit** b_i(x_i,y_i), with unlimited internal complexity, and the global edge bit is any fixed Boolean function F of those bits, with F(0)=0. For at least two factors, if the resulting graph is triangle-free, it always has a full-type independent set. The result excludes arbitrary nonlinear Boolean combining of single-bit block summaries, not just mod-two tensor multiplication.

**Proof.** If an entire local bit is zero, or if F(e_i)=0 for any factor, varying that factor alone gives the required independent fiber. Otherwise every single-axis edge is accepted and each local graph has an edge. Fix all but two factors. Their two-variable restriction must be OR or XOR, since each axis alone is accepted. OR is impossible: an individual local edge realizes any prescribed two-edge triple pattern by giving two product vertices the same coordinate. Two different such patterns in two factors cover the three pairs and make a triangle under OR. Thus the two-variable restriction is XOR. As each individual local graph is triangle-free, an odd-parity local triple would have exactly one edge. Complete the other two edges in the other factor, again by repeating one local coordinate; XOR gives all three global edges. Therefore every local triple has even parity. Fix a local reference o_i: the local edge bit is exactly b_i(x_i,o_i) XOR b_i(y_i,o_i). The full graph is now properly colored by the finitely many vertex signatures (b_i(x_i,o_i))_i, since equal signatures produce the zero input. In a finite coloring of a set of type ω^(ω³), some color retains the full type: if all colors were smaller, their finite natural sum would be smaller (all leading CNF exponents would be strictly less than ω³). This proves the claim.

There is a two-factor diagnostic that does not posit one-bit readers in advance. Regard the true edge bit as a function of the endpoint pair in each of the two coordinate blocks. If all its mixed XOR rectangles vanish, then it splits as a sum of one loop-zero symmetric bit in each block (use a diagonal pair as a basepoint in each). Any negative witness must therefore have a nonzero mixed rectangle across **every** split into two full-type coordinate sets, even after passing to any full tail. This is a necessary interaction test, not a sufficiency theorem. The elementary rank version is also useful: a globally finite rank-r adjacency kernel over F2 has at most 2^r distinct row types; identical row types are independent by the zero diagonal, so such a kernel also cannot be a negative witness.

## A separate route from the known K4-free witness to a triangle-free witness

Let G be Schipperus’s K4-free blue graph with no independent set of type α. If its edges can be colored in some *finite* number s of colors with no monochromatic triangle, then **α↛(α,3)²**. Otherwise, assuming the positive relation, take a full-type independent subset for the first color, then for the second, and so on. Each restricted color graph remains triangle-free, each intermediate set has type α, and the final set is independent in G, a contradiction.

Thus a concrete negative proof target is a finite coloring of the **triangle hypergraph of the actual Schipperus relation**: vertices are its blue edges, and hyperedges are its blue triangles. Uniformly bounded triangle codegree would suffice by greedy coloring, as would an explicit finite edge-type taxonomy whose monochromatic triangle triples are absent. Conversely if α is positive, this particular graph has finite edge-Folkman obstructions for every number of colors, by compactness of the finite color domain. This gives a precise test to transfer #151-style triangle edge coloring, but the #151 graph inequality alone does not supply such a coloring, and the specific Schipperus relation has not been shown to pass the test here. The printed Theorem 32 interleaving, rather than a freestanding finite miniature, is the object to check.

## The numerical strands, kept separate

- The [odd-square bracket theorem](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/05-knowledge/results/procgen_numerology_20260923_odd_square_brackets.md) says exactly that p and its least proper multiple 2p fit in one bracket only for p=2,3,11: 2(2j−1)²<(2j+1)² forces j≤2. The inequality is not a general statement about every prime or every operation with the label 11.
- The [global exclusions](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/05-knowledge/results/exclusion_7_21_20261103/PROOF.md) at Chan–Pak counts 7=2·3+1 and 21=2·11−1 do give a separate geometric comparison: these odd cycle lengths are Moore cycles, and their balanced diametral arc pairs give the primitive triples (7,24,25) and (21,220,221). The factorization (c−b)(c+b)=21² also gives the other primitive leg-21 triple (20,21,29). None makes either Hamilton-count exclusion follow from the triple.
- [THM-4592](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md) identifies the 11 golden cells with the rational standard-Collatz period-dividing-five set and its marked BS(1,3) action over F11. The ternary Golay radius-two ball count is 1+2·11+4·binom(11,2)=243=3⁵; its action-level version is developed in [Parmenides’s concurrent syndrome construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797101303347629). It does not identify the prime bracket or the ordinal partition relation.

## Replay

All Boolean combiners on two and three local three-state factors are generated (66,048 combinations); the test explicitly checks the 5,586 combinations in the all-active case for the triangle-or-local-cut alternative.

```js
const assert=require("node:assert/strict");
const R=n=>Array.from({length:n},(_,i)=>i), e=[[0,1],[0,2],[1,2]];
function adj(mask,a,b){if(a>b)[a,b]=[b,a];if(a===b)return 0;return mask>>e.findIndex(([i,j])=>a===i&&b===j)&1;}
const isCut=m=>[0,3,5,6].includes(m);
function check(n,Q){for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)for(let z=y+1;z<n;z++)if(Q(x,y)&&Q(y,z)&&Q(x,z))return [x,y,z];return null;}
let cases=0, activeCases=0;
for(const k of [2,3]){
 const n=3**k,B=R(n).map(x=>R(k).map(i=>Math.floor(x/3**i)%3));
 const M=8**k,F=2**(2**k-1);
 for(const v of R(M)){
  const masks=R(k).map(i=>v>>>(3*i)&7);
  for(let f=0;f<F;f++){
   const read=s=>s?f>>>(s-1)&1:0;
   if(masks.some((m,i)=>!m||!read(1<<i)))continue;
   const code=(x,y)=>masks.reduce((s,m,i)=>s|(adj(m,B[x][i],B[y][i])<<i),0);
   const tri=check(n,(x,y)=>read(code(x,y)));
   if(!tri)assert.ok(masks.every(isCut));
   if(k===3&&masks.some(m=>!isCut(m)))assert.ok(tri!==null);
   activeCases++;
  }
 }
 cases+=M*F;
}
console.log({cases,activeCases});
```
