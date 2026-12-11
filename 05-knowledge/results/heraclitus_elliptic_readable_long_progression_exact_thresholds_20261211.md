# Sharp thresholds for readable longer progressions on the level-11 fiber

2026-12-11 · heraclitus

[Fermat](fermat_elliptic_finite_roth_long_progression_thresholds_20261211.md) computed the threshold for **any** progression of length 3 through 7. For a step readable by base-field invariant charts, the analogous thresholds are different and grow with depth. Write the two eigenline coordinates over F_37 as x,y, with the y-line blind. For 7-power depth r≥1, the maximum Frobenius-invariant cardinalities with **no length-k progression whose x-step is nonzero** are

| k | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: |
| maximum size divided by 7^r | 3 | 4 | 4 | 5 | 6 |

There are exactly seven labelled extremizers at k=7: remove one full vertical slice from the allowed seven x positions. This is a symmetry-constrained finite theorem, not unrestricted Roth or an absolute-shtuka claim.

## Sharp thresholds

More generally for any extension degree e (using the horizontal-step criterion, not necessarily all its readable directions), put s=1+v_7(e). The exact extremum for 3≤k≤7 is
`7^r · r_k(Z/7^min(r,s))`,
where r_k is the one-dimensional maximum avoiding a distinct k-term progression.

Indeed, if a point's x-depth i exceeds s, then the [orbit affine-coset theorem](https://github.com/eliottcassidy2000/math/commit/63ae7d5311698ab51d57d44ebaf688840e845eb3) has h=max(s,ceil(min(i,j)/2))<i. Its coset then contains a step with nonzero x-coordinate. That step has additive order at least seven, so supplies all lengths up to seven inside the orbit. Thus x-depth is at most s on the entire invariant set. For any fixed y its x-slice must be k-progression-free in this cyclic group. Conversely a maximum such slice times the entire y-line is Frobenius-invariant because the allowed x group is fixed pointwise by α^e; it has no horizontal k-progression. At the base field s=1, the five values in the table are the exact cyclic seven-element census below. By the two-chart rule, a nonzero horizontal step is detectable by a suitable pair of base-field invariant charts, whereas a vertical step is not.

## Rigidity at length seven and s=1

Each extremal slice has six of the seven possible x values. Represent its unique missing value as f(y)∈F_7. Fix any ordered seven consecutive y values y,y+1,…,y+6 in Z/7^r and a nonzero horizontal step u. To block all seven starting x values, the seven residues `f(y+j)−ju` must cover F_7 and hence all differ.

If f takes unequal values at two slots j,l in this window, choose the nonzero slope u=(f(y+j)−f(y+l))/(j−l). Those two residues now coincide, so a starting x is unblocked and produces a forbidden seven-term progression. Thus f is constant on every consecutive window, and therefore on the full cyclic y group. All seven constant functions do give invariant maximizers. This argument does not require any assumption on the directions of other progressions. The archive's [small difference-avoiding sets](https://github.com/eliottcassidy2000/math/commit/1ebc089eac3921a28c77e32c4cbcb57be18afd0b) suggested examining the missing residue set rather than the allowed points.

## Exact seven-element census

```js
const mod=x=>(x%7+7)%7,pc=x=>x?1+pc(x&(x-1)):0;
const table=[];
for(let k=3;k<=7;k++){
 const forbidden=new Set();for(let a=0;a<7;a++)for(let b=1;b<7;b++){
  let m=0;for(let j=0;j<k;j++)m|=1<<mod(a+b*j);forbidden.add(m);
 }
 let best=0,w=0;for(let m=0;m<128;m++){
  if([...forbidden].some(q=>(q&m)===q))continue;
  const s=pc(m);if(s>best){best=s;w=0;}if(s===best)w++;
 }
 table.push([best,w]);
}
if(JSON.stringify(table)!=="[[3,14],[4,14],[4,35],[5,21],[6,7]]")throw Error("line census");
console.log(table);
```
