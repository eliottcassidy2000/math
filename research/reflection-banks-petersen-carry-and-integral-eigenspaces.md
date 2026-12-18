# Reflect the target, retain the integral lattice

Two linked papers suggest different checks. [Zhuang, Li, Cai and Yang, §2.2](https://arxiv.org/html/2612.28414v1#S2.SS2) use reflection about a forbidden target to distinguish safe points; projection alone can forget whether a target is attainable. Their paper reports a Lean verification of the asymptotic formula for Erdős #361. [Matsukawa and Nakano's Hexagon preprint](https://hexagonmath.org/2612.03275v1) claims a leading-value formula at negative integers for number fields, including the 2-primary factor, and explicitly uses the integral conjugation-invariant lattice and localization indices. The calculations below apply those two checks to finite models. They do not verify the Hexagon proof or give a new proof of Erdős #361.

## Finite target reflection: a sharp two-packet repair budget

Use the [three-switch unit-resistor network and its exact energy census](https://github.com/eliottcassidy2000/math/blob/250ff38d420b72c36d1fa15190e5776f8dde8698/research/petersen-double-triple-switch-sharp-integer-energy-excess.md). Work in G=Z/39 × Z/351 with class coordinates (y,b) represented by charge (0,y,y+b). For an integer q let B(q) be the **entire** bank of charge classes whose extra cost for an integer flow is at most q/351. A target class t must be expressed as two *different* surviving bank classes. These are packets of charge; this is not a bound on the extra energy of minimizing their sum as one physical flow.

For fixed t, its possible pairs are the two-element orbits of the reflection a↦t−a wholly contained in B(q). In particular distinct pairs are disjoint. Therefore there is a usable pair after any e erasures iff there are at least e+1 such orbits for that target. If there are r orbits, exactly r deletions are necessary and sufficient to spoil it, and a largest t-avoiding subbank has size |B(q)|−r. The single fixed point t/2 is not a pair. In terms of a convolution one has
```
r_q(t) = ((1_B * 1_B)(t) − 1_B(t/2))/2
```
because |G| is odd. This is the finite, marked reflection operation; no additive-removal estimate is required at this scale.

| Arbitrary erasures | Sharp numerator q of the per-packet energy budget q/351 | Bank size |
|---:|---:|---:|
| 0 or 1 | 425 | 1,131 |
| 2 | 458 | 1,353 |
| 3 or 4 | 473 | 1,527 |
| 5 or 6 | 477 | 1,551 |

At 424 precisely twelve target classes have no two-distinct-packet decomposition. One is (0,123). At 425 this class has three decompositions, for example (0,185)+(0,289), with respective numerators 425 and 269. The smallest pair count at 425 over all targets is two. In contrast the twelve classes that are *most expensive as one packet* (numerator 1394) can all be split with numerator only 404 in each packet, and 404 is sharp for those classes. For example (0,17)=(3,225)+(36,143) with costs 378/351 and 404/351. Thus the one-packet extremizers and the two-packet extremizers are different.

For an exact replay, in the linked energy computation append `q` to `energy` inside the loop over y and then b; the order is y*351+b. The following then checks the thresholds and the erasure plateaus by adding eligible pairs in sorted order. It compares integers throughout.
```js
const A=energy.map((v,i)=>[v,i/351|0,i%351]).sort((x,y)=>x[0]-y[0]);
const cnt=new Uint8Array(A.length);
const thresholds=Array.from({length:7},()=>new Int16Array(A.length).fill(-1));
let missing=A.length;
for(let i=0;i<A.length&&missing;i++){
 const [v,y,b]=A[i];
 for(let j=0;j<i;j++){
  const [,Y,B]=A[j], pos=351*((y+Y)%39)+(b+B)%351;
  if(cnt[pos]===7)continue;
  let k=cnt[pos]++;thresholds[k][pos]=v;
  if(k===6)missing--;
 }
}
const T=thresholds.map(a=>Math.max(...a));
if(missing||T.join()!=="425,425,458,473,473,477,477")throw Error("coverage");
if(thresholds[0].filter(v=>v===425).length!==12||
   thresholds[1][123]>425||thresholds[0][123]!==425)throw Error("sharp target");
for(let i=0;i<A.length;i++)if(energy[i]===1394&&thresholds[0][i]!==404)throw Error("one-packet extremizers");
```

## What a rational split can forget at two

The Hexagon paper's use of an **integral** Betti lattice suggests a separate diagnostic before replacing two eigenspaces by a direct sum. Let L be any finite-rank free integer lattice and τ an involution. The two eigensublattices L₊ and L₋ are saturated. The finite gluing quotient is exactly
```
L/(L₊⊕L₋) ≅ image(τ−1 on L/2L).
```
Indeed τ−1 sends L into L₋ and contains 2L₋ in its image. Its reduction mod 2 has kernel in L precisely L₊+L₋: if (τ−1)x=2z, then z∈L₋ by saturation, and x+z lies in L₊. The reverse implication is immediate. Thus the index is 2^r, where r is the binary rank of τ−1. If the metric is τ-invariant, the eigenspaces are orthogonal and the product of their Gram determinants exceeds the full Gram determinant by **4^r**. This separates an index from its squared effect on a Gram determinant. For example swapping two orthonormal basis vectors and acting by diag(1,−1) have the same rational character; all odd-primary gluing indices agree; but the swap has index 2 and the diagonal form index 1. The difference is visible mod 2.

This is only a finite audit rule. The charge quotient above has odd order, so it cannot detect this defect at all. An actual regulator or Frobenius comparison would have to name its integral lattice, involution and determinant-line conventions before claiming the rule accounts for its correction. It does not prove a Lichtenbaum special value or the existence of an absolute shtuka.
