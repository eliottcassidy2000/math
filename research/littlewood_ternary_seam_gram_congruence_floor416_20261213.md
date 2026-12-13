# Ternary seam: the 243-row lower floor rises to 416

Every unrestricted ternary covector board on 243 rows has **at least 416 zero pairs**. The 27-flat construction still gives 972, not an equality claim. Averaging over affine five-flats gives the density floor **416/29,403** at higher ranks. This strengthens the [single-reservation 403 proof](https://github.com/eliottcassidy2000/math/blob/b638753ebf67ed9e9b31af0af282fd88c464874c/research/littlewood_ternary_seam_single_reservation_floor403_20261213.md).

## Three extra local restrictions

Retain its notation on an 81-row four-flat: m zero comparisons, independence number α after adding infinity, τ=82−α, e_C edges inside the complementary cover C, and v nonisolated vertices. All τ vertices of C are nonisolated in the bipartite crossing subgraph; by Kőnig, at least τ−e_C vertices of the independent side must also be nonisolated. Thus improve the previous volume bound to **v≥2τ−e_C**. Keep the two other volume inequalities and the clean-vertex subset bound from that proof.

**A saturated Gram span forces degree congruences.** As in the [39-pair tensor proof](https://github.com/eliottcassidy2000/math/blob/9e12d8fa37c2015d132fb901bcc0171dfd7a0e5a/research/littlewood_ternary_seam_projective_cap_floor39_20261213.md), the independent-set tensors have Gram G=J−I in a nondegenerate 54-dimensional space. At α=55 the rank is 54. The sum of the 55 tensors is perpendicular to their entire span (each row sum is 54), hence zero. Pairing any new tensor with that sum gives 55−deg_I(u)≡0 mod 3. No cover vertex is clean, because a clean edge difference would be nonzero and perpendicular to the full tensor space. Its crossing degree is therefore at least 4. At α=54 the Gram is invertible and G⁻¹=−I−J. Any cover tensor has readout with t=54−deg_I(u) ones, so its norm is −t−t². This vanishes only when deg_I(u)≡0 or 1 mod 3. The same impossibility of clean degree one gives crossing degree at least 3. These conditions put m−e_C≥4τ or ≥3τ respectively.

**Replace 30 by the exact projective cap bound 20.** Use Pellegrino's cap theorem in PG(4,3), as treated in [Hill's classification of the 20-caps](https://www.sciencedirect.com/science/article/pii/S030402080873322X). As before use bounds 0,1,2,4,10 in lower vector dimensions; for dimension six or above, omit the cap bound.

**Exclude the two low-volume equality graphs.** If α=44 and m=56 or 57, the bound v≥3τ−m is strict. To see this, equality would make the random-order independent set bound tight at every nonisolated vertex: all degrees would be one or two, since 1/(d+1)>(4−d)/6 at any d≥3. Every component must then be complete. In a connected noncomplete component one can order vertices from a root outwards so only one is earlier than all its neighbors, but its actual independence number is at least two, contradicting equality of the average with the maximum. Thus the nonisolated graph consists of edges and triangles, specifically two edges and eighteen triangles at m=56, or nineteen triangles at m=57.

Choose one representative per component, including isolates. For each isolated edge take one tensor difference; for each triangle take *two* differences to the representative. Each chosen difference is perpendicular to the representative span and to all the other differences, including its triangle mate. The two differences from a triangle are not proportional: if their rank-two supports agree, the third lift is a nontrivial combination of the other two and its square has a nonzero cross tensor. The selected projective points form a cap. For triples from three different components this is the earlier cap lemma. For two from one triangle and one from elsewhere, the former tensors are supported in the completely singular span of that triangle. Any linear combination still has image there; the outside tensor's support cannot be there because every cross pairing is nonzero. This would give a 38-cap in a projective space of vector dimension at most five, impossible. Hence add one to 3τ−m in the two cases.

## Affine counting and integer replay

Set e=m−39. The strengthened local volume envelope below gives (2m−v≤53e/17) for 0≤e≤45. For e≥46 this follows from (v≥τ≥27), since 2e+51≤53e/17. The single-reservation count now gives
```
13(2M−243) ≤ (53/17)(40M−39·363).
```
At M=415 this fails: after scaling, 129727>129479. The budget side grows faster with M, so all smaller boards are excluded.

```js
const cap=[0,1,2,4,10,20], C2=k=>k*(k-1)/2;
function cliques(n,c) {
 if(c===Infinity)return 0;
 if(c===0)return n===0?0:Infinity;
 const a=Math.floor(n/c),b=n%c;
 return (c-b)*C2(a)+b*C2(a+1);
}
function maxTrim(m){
 let bound=-Infinity;
 for(let a=55;a>=1;a--){
   const t=82-a;if(t>m)continue;
   const d=54-a+(a%3===1?1:0),c=cap[Math.floor(d/2)]??Infinity;
   let emax=-1;
   for(let eC=0;eC<=m-t;eC++){
     if((a===55&&m-eC<4*t)||(a===54&&m-eC<3*t))continue;
     const L=Math.max(0,2*t-m+eC);
     if(L<=t&&cliques(L,c)<=eC)emax=eC;
   }
   if(emax<0)continue;
   const v=Math.max(3*t-m+Number(a===44&&(m===56||m===57)),
     Math.ceil(2*m*t/(2*m-t)),2*t-emax);
   bound=Math.max(bound,2*m-v);
 }
 return bound;
}
for(let e=0;e<=45;e++)if(17*maxTrim(39+e)>53*e)throw Error([e,maxTrim(39+e)]);
if(maxTrim(56)!==53||17*(2*46+51)>53*46)throw Error("envelope");
const need=M=>17*13*(2*M-243),budget=M=>53*(40*M-39*363);
if(need(415)!==129727||budget(415)!==129479||need(416)>budget(416))throw Error("floor");
console.log("Local single-reservation envelope 53e/17; unrestricted 243-row floor 416");
```
