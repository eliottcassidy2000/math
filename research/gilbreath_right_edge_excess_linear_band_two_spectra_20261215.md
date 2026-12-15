# Localizing Pascal excess needs only a logarithmic height cut

The [double-inner edge spectrum](https://github.com/eliottcassidy2000/math/blob/d5f2a6c1f9cd05b895320c3d6ebf739bd03b6907/research/gilbreath_double_inner_color_edge_excess_reflection_20261215.md) and the [eight-to-six color transition](https://github.com/eliottcassidy2000/math/blob/4cadb6f385cb73f65711120cf51e24840909e8ec/research/gilbreath_near_dyadic_eight_six_color_plateau_20261215.md) use the same right edge but at different budgets. Here is a larger exact band, covering both penultimate-hole families. The maximum active height is logarithmic in the excess, and the two parity-normalized spectra have different densities.

Use the same pinned nonnegative wall. Let k be odd and fix zeros on the right parent B's first-column support at the penultimate leaf and optionally both the first and last leaves, with common optional flag d in {0,1}. The leftmost extra leaf of the paired cones can have either flag. Thus in the paired numbering the zero at k is mandatory, those at 1 and k+1 have flag d, and that at 0 is arbitrary. The all-plus B half-defect is k+2d. Seek exactly r=k+2d+E, for even E≥0, with r<2^(k−1) so M=2^k−r has the stated first ambiguous column.

Let H be the first integer h≥3 with 2^(h−1)>2h+3E. In the band
```
k ≥ H,    2(k+2−H)>E,
```
the chosen word can realize r **iff** E/2 belongs to the spectrum S(d) below. In particular the depth threshold for complete localization is E/2+O(log(2+E)), rather than requiring k of order twice the excess. It is a sufficient band, not a claim that the boundary is sharp.

## Why the whole extra charge is on one edge

A right parent in column j of the B cone has first-column half-defect at most j+1: the optional first and last holes weigh at most one each, and the mandatory penultimate hole weighs at most j−1 for j≥2 (it has at most one leaf farther right). Its accumulated extra half-defect is at most E because its weights into the top are at least one and all extra charges are nonnegative. If the subtraction is at level h≥H, this right parent therefore has height at least 2^(h−1)−2(h+E)>E; a positive subtraction would spend too much. This estimate continues to hold above H by exponential growth. For h<H an interior gate has multiplicity at least k+1−h≥k+2−H, and a positive charge has even subtracted height at least two. The band inequality excludes it. On the exterior left edge below H the inward neighbor is maximal, because it misses the far two right leaves; the initial left edge is never larger, so legal minuses cost zero. Consequently only the outside right edge can contribute positive extra charge. The left parent A may be built all-plus since this edge does not touch it; its half-defect is at most k+2d.

## The two exact spectra

At height h=2 the outside right value is 2(1−d). Thereafter until the permitted levels end, its other parent has height 2^(h−1)−2. Subtracting is legal: the previous outside value is at most its all-plus cap 2^(h−1)−2(h−2+d). Write z for *half of the extra half-defect* above the all-plus right value. On going from height j to j+1, a plus keeps z and a minus sends it to
```
R_j(d)−z,   R_j(d)=2^(j−1)−(j−1+d).
```
Start with S_1(d)={0}, and for j≥2 take the union of the old set and its reflection in R_j(d); S(d) is the union over j. A new reflected point is at least R_j−R_(j−1)=2^(j−2)−1 for j≥3. When j+1≥H this exceeds E/2, by the choice of H. So the infinite spectrum gives exactly the finite admissible test, and every accepted value is constructible by adding at later stages (including the last one, where the fixed parent has an additional deficit 2d).

At j=4 the d=0 set is {0,1,2,3,4,5}; the d=1 set is {0,1,3,4}. For higher stages the copies are disjoint and the lengths are 2^(j−1)−O(j). Their densities among z are respectively **3/4 and 1/2**. For arbitrary prefixes, the stage word is symmetric and the new word is two identical copies separated by the missing interval. At density α the second copy starts with discrepancy α, because its start is R_j−R_(j−1)=2^(j−2)−1 and the old block has α·2^(j−2) points. The running maximum thus grows by O(1) per stage, giving an O(log(2+X)) counting error separately for each spectrum. Interlacing the parities yields the earlier 5/8 density and the [logarithmic discrepancy phenomenon](https://github.com/eliottcassidy2000/math/blob/d7008f239ffff80faf2616f354b180b31f8c1e70/research/gilbreath-reflected-edge-spectrum-discrepancy-linear-log.md). These are densities of integer model parameters, not of prime windows.

## Exact replay

The two criteria below compare 2,050 admissible choices at the smallest odd k satisfying the band. The finite numerical test reverses the outside edge with the stipulated all-plus interior; the localization proof is what excludes any other repair.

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
