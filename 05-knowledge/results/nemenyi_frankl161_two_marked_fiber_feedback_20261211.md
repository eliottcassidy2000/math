# Two marked fibers strengthen the 161-set Frankl feedback

The [161-set draft](https://github.com/long-mathematics/frankl-union-closed-sets/blob/main/research/finite161/README.md) proves its bound under stated upstream inputs and still awaits independent review. Its first open size is 161. The [earlier saturation calculation](https://github.com/long-mathematics/frankl-union-closed-sets/blob/main/research/feedback/saturation151/research_note.md) found stronger edge floors by looking at one tight column at a time. The following joint cut is a rigorous new input for the next calculation, not an exclusion of size 161.

**Consequence.** In a stabilized minimum counterexample of size 161 with exactly three columns of degree 80, suppose every other degree is at most 77. Then each tight direction has at least **10** complete edges and **5** residual edges, improving the previous **9** and **4**. Thus the sums are at least 5n+15 complete and 2n+9 residual edges. If a tight direction has exactly 10 complete edges, one of the two other tight columns is present in *all ten* lower endpoints, and the third is present in exactly four. With other degrees allowed up to 78, a nine-edge tight direction instead forces a degree-78 column with a basis member containing both that column and the tight direction.

## The marked-fiber cut

Write P_x for lower endpoints of complete direction-x edges: B omits x and both B and B∪{x} belong to the family. If A is a member omitting x and B is in P_x, then B∪A also lies in P_x by joining A with both lifts.

A basis member means a nonempty member that is not the union of two proper members. Every nonempty member is the union of the basis members below it, and deleting any collection of basis members leaves union closure intact. The input B(79)≤158 means any two basis members jointly miss at least one tight column; otherwise deleting them would leave at least 159 members at cap 79. Since all three tight columns occur, no basis member contains two of them. For each tight y, the basis members containing y have intersection {y}: another point in their intersection would dominate its degree-80 incidence column, hence be its clone, which was already identified.

Take x tight and write y,z for the other tight points. For a trace U⊆{y,z}, let r_U be the number of B∈P_x with that exact trace. For any U⊂V, join B in the U-fiber with one basis member containing each new point of V∖U. These basis members omit x and all other tight points. All resulting members are therefore in the V-fiber. Their intersection, as the choices vary independently, is B∪V. Distinct B in the U-fiber give distinct intersections. The V-fiber is closed under unions, so when occupied it has a top, which need not be used when enumerating intersections. This proves

    r_U ≤ 2^(r_V−1) if r_V>0, and r_U=0 if r_V=0.

This is stronger than merging both strata before taking intersections. It extends to any set of marked columns for which each marked point has a collection of generators avoiding x and the other marks and intersecting just in that point.

For the two marks write (a,b,c,d) for the 11,10,01,00 counts. In the inequality N(k,ℓ) meaning ℓ≤2^(k−1) when k>0 and ℓ=0 otherwise, the five cuts are

    N(a,b), N(a,c), N(a,d), N(b,d), N(c,d).

If j_y = a+b = 4, the cases a≤1 fail N(a,b). At a=2 we have b=2, c≤2,d≤2, so r≤8. At a=3 we have b=1, c≤4,d≤1, so r≤9. At a=4 we have b=0, so d=0, and z lies in all r endpoints. Also, whenever both j_y=j_z=4, the five cuts give r≤8: at a=2 use the foregoing bound, at a=3 use b=c=1,d≤1, and at a=4 only the 11 fiber is allowed. If j_y=j_z=3 the same check gives r≤6 (a=2, b=c=1,d≤1; a=3 has only 11; a≤1 impossible).

## Returning the cut to the projection

Use the [cap projection lemma](https://github.com/long-mathematics/frankl-union-closed-sets/blob/main/research/feedback/notes/capped_edge_bootstrap.md) in the minimum stabilized representative. To avoid confusing notation with the 00-cell above, call the drop in maximum degree after deleting x q. The projection leaves 161−r members at cap 80−q, so r≥2q+1. Every minimizing column has j≥2, where j counts its occurrences in the x-edge bases. The standard residual edge count is at least r−q−1. The single-mark bound r≤j+2^(j−1) applies to either other tight point.

If r=2q+1, the quotient has even size exactly twice its cap and must have two or more points at that cap. Otherwise delete a minimal member through the unique maximum to produce a smaller counterexample. The projected top survives (the sizes here are all greater than two).

When every nontight deficit is at least 2, the earlier argument gives r≥9 and q≥4 in any r=9 case: for r≤8, a q≤3 minimizing point must be tight, the one-mark bound excludes r=8, and at r=7 both tight points would need j=3, contradicting the two-mark bound. For r=9 we have q=4 and two projected maxima. If deficits are all at least 3, both must be the other tight columns with j=4. That violates the joint bound. If a deficit of 2 is allowed, at least one maximizer must be such a point w with j_w=2. The point w is maximal as a column: strict inclusion would require a gap of at least five in the stabilized representative. If no basis member contains both x and w, the single-mark intersection bound at j_w=2 would give r≤4. So a degree-78 basis neighbor is required.

For r=10 and nontight deficits at least 3, q≤4 and a minimizing column is one of y,z. Their j's must be at least 4, by the one-mark bound; thus some j is exactly 4. The marked-fiber cases above give (a,b,c,d)=(4,0,6,0) up to swapping labels. In every r≥10 case, r−q−1≥floor(r/2)≥5 gives the advertised residual improvement.

The same deductions work at any odd minimum 2D+1 for which the preceding cap theorem B(D−1)≤2D−2 is available. For 161 this uses the proposed 161 bound but no new inference from an unproved 163 bound, so the dependency points in the correct direction.

## What to feed into the next certificate

Reserve x,y,z together in the prefix recurrence and count the four types of **direction-x edges**, not merely the eight populations of rows on the three marked coordinates. At a ten-edge direction there is no x-edge in the z-absent half. For the simultaneous projection dropping x,z, no fiber over the other axes has a full square. Each occupied two-bit fiber with an edge is therefore a tree, and a fiber with two opposite corners has one collision but no edge. In this branch the exact simultaneous collision count is r_x+r_z plus the number of diagonal-only fibers. These are concrete constraints that can be supplied to the next cap and entropy model; no gain from integrating them into the full mixed-rank certificate is claimed yet.

The residual entropy coefficient can use five rather than four disjoint pairs in each named tight direction, but only when none of the corresponding bits is already charged by an overlapping reserved-prefix correction.

## Exact arithmetic replay of the small trace cuts

```js
const N=(top,lo)=>top===0?lo===0:lo<=2**(top-1);
function profiles(r){
 const out=[];
 for(let a=0;a<=r;a++)for(let b=0;b+a<=r;b++)for(let c=b;c+a+b<=r;c++){
  const d=r-a-b-c;
  if(N(a,b)&&N(a,c)&&N(a,d)&&N(b,d)&&N(c,d))out.push([a,b,c,d]);
 }
 return out;
}
function possible(r,minDeficit){
 return profiles(r).filter(([a,b,c,d])=>{
  const j=a+b,k=a+c;
  if(!N(j,r-j)||!N(k,r-k))return false; // existing one-mark bound
  for(let q=2;q*2+1<=r;q++){
   // If q<minDeficit+2, every projected cap maximizer must be tight.
   if(q>=minDeficit+2)return true;
   if(Math.min(j,k)===q && (r>2*q+1 || j===k))return true;
  }
  return false;
 });
}
for(let r=5;r<=9;r++)if(possible(r,3).length)throw Error("early branch "+r);
if(JSON.stringify(possible(10,3))!=="[[4,0,6,0]]")throw Error("ten-edge profile");
if(possible(9,2).filter(([a,b,c,d])=>a+b===4&&a+c===4).length)
 throw Error("two tight minimizers at nine edges");
console.log("No five-through-nine edge type at nontight deficit >=3");
console.log("Ten-edge profile, up to swapping the two marks:",possible(10,3));
```
