# Widened Collatz center budgets can differ by at most 18 between rails

The [exact budgets at D=4,16,64](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md) show that the sign of the rail advantage reverses. Here is a uniform theorem: in the same grouped CRT-center model, for any permitted widening D and **any prescribed feasible nonzero-mask multiset**, the optimal number of occupied affine centers differs by at most **18** between rails. The result also holds if the multiset is optimized on each rail under any common constraint on the mask counts, in particular tight length 888D and distance 192D. Subtracting the same 72D mandatory centers leaves the bound unchanged. It does not assert the true difference ever reaches 18.

## Reflection exactly preserves all interior inventories

Use the [centered widening chart](https://github.com/eliottcassidy2000/math/blob/cc92495b2625b30efad844b0b20e0a7cf62932d5/research/collatz-widened-centered-all-supports-square-root-lift.md). For the signed rails take original common roots M_+, M_- with M_+ + M_- = K-12, where K is a sufficiently large common multiple of 371712 and the phase denominators (242 suffices for the latter). Their root residues add to -12 mod 371712, as needed. Their widened centered roots X_+,X_- then sum to DK. The two widened chart offsets a_+,a_- satisfy a_+ + a_- = 12D. At phase theta=j*rho_i, stripping the center theta X_s gives the interval
```
[-j a_s, j(12D-a_s)).
```
The integer reflection at that phase is P_- = theta DK - P_+. It preserves affine-center grouping because P_-/theta = DK-P_+/theta. It sends the interval above to the other rail's interval with the two endpoint decisions reversed. Thus every product whose phase-center coordinate is not an endpoint has the identical mask. For sufficiently large roots distinct phase strips are disjoint, and no phase with a queried product at the upper cap 31 contributes a boundary strip.

At phase theta=j*rho_i, dividing the interval endpoints by theta gives the two center *locations*
```
X_s - a_s/rho_i,     X_s + (12D-a_s)/rho_i .
```
They do not depend on j. The nonzero boundary inventory on the destination rail is therefore supported by ten left centers and at most ten right centers. A right endpoint at site i has nonzero mask precisely if some strictly larger index j' is present at the same phase, i.e. another strip strictly contains that endpoint. Distinct sites at one phase have distinct j, and the nesting is exact. Sites 0 and 4 never have a larger index at a common phase under the cap. The following integer replay for the ten ratios supplies one phase for each of the other eight sites, and checks the two missing sites exhaustively.

## Lifting an arbitrary chosen code

Reflect the selected interior products and retain their occupied center keys. Discard the products at endpoints on the source. Now add *all* destination endpoint centers. The whole endpoint inventory on the destination has the same mask counts as on the source: total stock by mask is equal because the two sides of each shell together contain 12D times the difference of its wrap indices, and the interiors already match bijectively. Hence the added centers can supply every discarded count, including the full forced mask-584 inventory when that is part of the target. No product is reused. This produces a bank with the same mask counts using at most 18 extra centers. Reverse the construction for the opposite inequality. The step does not conserve individual raw baselines, so no corresponding statement about arbitrary raw words is being assumed.

```js
const Z=[[1,1],[21,11],[26,11],[27,22],[126,121],[156,121],[216,121],[336,121],[16,11],[36,11]];
const E=new Map(),right=Array(10).fill(null);
Z.forEach(([a,b],i)=>{for(let j=1;j<=30;j++){
 const phase=242*j*a/b;
 if(!Number.isInteger(phase))throw Error("nonintegral phase");
 if(phase>=31*242)continue;
 if(!E.has(phase))E.set(phase,[]);
 E.get(phase).push([i,j]);
}});
for(const [phase,A] of E)for(const [i,j] of A)
 if(A.some(([,k])=>k>j))right[i]??=phase;
if(JSON.stringify(right)!=="[null,5082,6292,6534,null,6552,4752,7392,3872,5544]")
 throw Error("boundary census");
```

This turns the numerical sign change into a bounded boundary effect. It is independent of the widening magnitude, the target distance, or how the mask counts are jointly optimized. It neither supplies the exact common asymptotic slope nor changes the square-radius question.
