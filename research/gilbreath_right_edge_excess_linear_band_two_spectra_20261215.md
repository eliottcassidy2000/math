# Localizing Pascal excess needs only a logarithmic height cut

The [double-inner edge spectrum](https://github.com/eliottcassidy2000/math/blob/d5f2a6c1f9cd05b895320c3d6ebf739bd03b6907/research/gilbreath_double_inner_color_edge_excess_reflection_20261215.md) and the [eight-to-six color transition](https://github.com/eliottcassidy2000/math/blob/4cadb6f385cb73f65711120cf51e24840909e8ec/research/gilbreath_near_dyadic_eight_six_color_plateau_20261215.md) use the same right edge but at different budgets. Here is a larger exact band, covering the two penultimate-hole families. The maximum active height is logarithmic in the excess. The right-edge spectra are different; in the single-inner family the shared left edge can also spend one charge, subject to parent A's budget.

**Corrected version.** The initial text omitted that shared-left-edge charge when the leftmost leaf of B is maximal. The exact joint test below restores it. The earlier 8, 8, 6, 8 counts are unchanged.

Use the same pinned nonnegative wall. Let k be odd and fix zeros on the right parent B's first-column support at the penultimate leaf and optionally both the first and last leaves, with common optional flag d in {0,1}. The leftmost extra leaf of the paired cones can have either flag. Thus in the paired numbering the zero at k is mandatory, those at 1 and k+1 have flag d, and that at 0 is arbitrary. The all-plus B half-defect is k+2d. Seek exactly r=k+2d+E, for even E≥0, with r<2^(k−1) so M=2^k−r has the stated first ambiguous column.

Let H be the first integer h≥3 with 2^(h−1)>2h+3E. In the band
```
k ≥ H,    E<2(k−2),
```
the exact joint test is given below. In particular the depth sufficient to localize corrections to exterior edges is k≥max(H, E/2+3); H is logarithmic in E. The stronger restriction arises only if seeking a right-edge-only test without inspecting the left charge.

## Why only exterior edges can pay the extra

A right parent in column j of the B cone has first-column half-defect at most j+1: the optional first and last holes weigh at most one each, and the mandatory penultimate hole weighs at most j−1 for j≥2. Its accumulated extra half-defect is at most E because its weights into B are at least one and all extra charges are nonnegative. A positive subtraction at level h≥H would thus cost at least 2^(h−1)−2(h+E)>E.

If there is a positive *interior* correction, take its lowest level h. Its right-child cone is strictly interior and has no positive lower corrections, so it is all-plus numerically. It contains at most the penultimate hole, which, if present, is its rightmost leaf. At h=2 any positive correction costs at least 2(k−1). At h≥3 it costs at least (k+1−h)(2^(h−1)−2)≥2(k−2): this expression starts there at h=3 and is nondecreasing while an interior gate exists. This contradicts the band hypothesis.

For d=1 the left exterior starts below its maximal inward neighbor, so it never pays a positive charge below H (and none is possible at larger heights). For d=0 it starts at equality and can subtract once at any level h with 2≤h<H. This spends L=2^(h−1) in B. It falls below its inward neighbor after such a subtraction and cannot repeat. The very same subtraction is inside A and there has multiplicity k+1−h. Thus it spends L(k+1−h) in A, whose all-plus half-defect is 1+a, where a is the leftmost extra flag. Conversely take all other choices in A to be plus unless a shared correction is prescribed. The full list of compatible charges is L=0 and
```
L=2^(h−1),    2≤h<H,    L≤E,    1+a+L(k+1−h)≤k+E
```
when d=0; for d=1 only L=0. Right-edge corrections are outside A. The left correction cannot affect the inward driver on that right edge until the last level (all earlier driver cones miss B's leftmost leaf). The last level is plus and adds exactly this charge. Therefore the exact test is whether (E−L)/2 lies in the fixed-d **right-edge** spectrum for an allowed L.

## The two exact right-edge spectra

At height h=2 the outside right value is 2(1−d). Thereafter until the permitted levels end, its other parent has height 2^(h−1)−2. Subtracting is legal: the previous outside value is at most its all-plus cap 2^(h−1)−2(h−2+d). Write z for *half of the extra half-defect* above the all-plus right value. On going from height j to j+1, a plus keeps z and a minus sends it to
```
R_j(d)−z,   R_j(d)=2^(j−1)−(j−1+d).
```
Start with S_1(d)={0}, and for j≥2 take the union of the old set and its reflection in R_j(d); S(d) is the union over j. A new reflected point is at least R_j−R_(j−1)=2^(j−2)−1 for j≥3. When j+1≥H this exceeds E/2, by the choice of H. So the infinite spectrum gives exactly the finite right-edge test, and every accepted value is constructible by adding at later stages. At the last step the fixed parent also carries the extra left charge, if any, and the other optional leaf.

At j=4 the d=0 set is {0,1,2,3,4,5}; the d=1 set is {0,1,3,4}. For higher stages the copies are disjoint and the lengths are 2^(j−1)−O(j). Their densities among z are respectively **3/4 and 1/2**. For arbitrary prefixes, the stage word is symmetric and the new word is two identical copies separated by the missing interval. At density α the second copy starts with discrepancy α, because its start is R_j−R_(j−1)=2^(j−2)−1 and the old block has α·2^(j−2) points. The running maximum thus grows by O(1) per stage, giving an O(log(2+X)) counting error separately for each spectrum. Interlacing the parities yields the earlier 5/8 density and the [logarithmic discrepancy phenomenon](https://github.com/eliottcassidy2000/math/blob/d7008f239ffff80faf2616f354b180b31f8c1e70/research/gilbreath-reflected-edge-spectrum-discrepancy-linear-log.md). These are densities of the **right-edge** spectra, not of the combined test with L allowed, and not of prime windows.

**Sharp distinction.** For k=9, a=0, d=0 and E=12, the pure right edge rejects E/2=6. A level-two left subtraction costs L=2 in B and 16 in A. The right edge then accepts (12−2)/2=5, and the actual two half-defects are 17 and 21. On the other hand, E<k−1 forbids every nonzero left charge even with a=0, so in that thinner band the 3/4 spectrum also counts the full single-inner family. In particular the four-color drop at r=k+12 already holds for odd k≥15. At k=9,11 the left charge admits both single-inner colors; at k=13 it admits only a=0. Including the four no-penultimate colors, the respective counts there are 6,6,5.

## Exact replay

The two criteria below check 2,050 **right-edge-only** choices, with the left edge set to plus. The example above checks the additional shared-left move by forward evaluation. The localization proof, not the numerical right-edge test, justifies the combined criterion.

```js
for(const d of [0,1]){
 let S=new Set([0]);
 for(let j=2;j<=14;j++){
  const R=(1<<(j-1))-(j-1+d),T=new Set(S);
  for(const z of S)T.add(R-z);S=T;
 }
 for(let E=0;E<=2048;E+=2){
  let H=3;while(2**(H-1)<=2*H+3*E)H++;
  let k=Math.max(H,H+E/2-1);if(!(k&1))k++;
  const r=k+2*d+E;
  let x=(1n<<BigInt(k+1))-2n*BigInt(r);
  for(let h=k+1;h>=2;h--){
   const a=(1n<<BigInt(h-1))-2n*BigInt(1+(h===k+1?d:0));
   x=x>=a?x-a:a-x;
  }
  if((x===2n*BigInt(1-d))!==S.has(E/2))throw Error([d,E,k]);
 }
}
```
