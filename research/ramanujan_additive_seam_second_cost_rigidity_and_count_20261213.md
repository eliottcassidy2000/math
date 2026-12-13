# The second-cost seam masks are exactly single-row edits

At every rank n≥15, write q=2^n and s=q/16. The [exact gap and optimal-half induction](https://github.com/eliottcassidy2000/math/blob/6966bb0372208cef3291c9da204542fc7a703689/research/hardy_additive_seam_all_ranks_after_gap_seed_20261213.md) give the second attained cost M₀+6s, where M₀=8·binom(q/8,2). **Every mask at that second cost comes from an optimal mask by changing one row by a covector nonzero on the common fiber direction.** Conversely every such edit attains the second cost. On named addresses the exact number of second-cost masks is
```
  [n choose 3]_2 · q · (q−8),
```
where [n choose 3]_2 is the Gaussian binomial coefficient. This counts masks, not covector assignments. The same classification holds at any smaller rank for a second-cost board known to contain a rigid optimal half and to obey the matched-half setup.

## Account for equality in the cross budget

Use the [matched-half lemma](https://github.com/eliottcassidy2000/math/blob/4d8811b5fff2623def968056b824e0d818ed1123/research/additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md). At the second cost the board has an optimal affine half H; each half has eight phases of s rows, and the cross-error word for a row of phase a on the other half lies in b+δ_a+RM(1,H). Write d_a for its distance to the affine code. These distances have common parity, d_a+d_c≥2s for a≠c, and Σd_a≤8s+6. The triangle bound uses the distance 2s from a two-fiber indicator to the affine code.

**Even distances.** If a distance were at most s−2, the sum would be at least 8s+12. So all distances are at least s, with at least five equal to s. At least three such minimizing words suffice for the phase-word step: any two such residuals are disjoint, and their affine offsets differ by a phase-affine word because an affine function nonconstant on the fibers cannot meet the two-fiber bound with equality. On a fiber where the common residual is nonconstant, three residuals using only two complementary nonempty supports cannot be pairwise disjoint. Thus b is phase-valued up to an affine offset. The eight-site affine code then gives d_a=s in every phase, with a common translation matching the fibers, exactly as in the cited lemma. Replacing the cross words by their phase minimizers yields a full optimal pullback on the same named rows; its internal comparisons are unchanged from the corrections, as in the matched-half proof.

A nonminimizing row consumes at least 2s cross excess, so at most three rows differ from that pullback. Each changed row would add at least 6s when edited alone; combined edits can lower the sum of their individual gains by at most twice the number of pairs of changed rows, since only their shared edges could be double-toggled. For two or three rows this still exceeds 6s. There is exactly one changed row. Its added covector must be nonzero on the common fiber direction, since otherwise it toggles no original bad edge and adds 8s.

**Odd distances.** The only possibility is one d_a=s−1 and the other seven d_c=s+1; indeed an entirely higher list or any lower minimum violates the sum ceiling. All cross rows attain their individual minima and the other half has optimal internal cost, because the lower cross total alone exhausts the available 6s. Choose the residual R₀ for a row of the short phase and one residual R_i for each other phase. For every i>0, |R₀△R_i|≥2s, so R_i is disjoint from R₀ and the two affine offsets differ by a phase-affine word. For i,j>0, the same bound gives |R_i∩R_j|≤1. After the affine offset of R₀ is subtracted, the restrictions of all residuals to any given fiber are a common support or its complement. On a nonconstant fiber, every R_i for i>0 must choose the complement of R₀ by disjointness. Their pairwise intersection bound permits only one such fiber and only one point x in that complement. At least one nonconstant fiber is needed because |R₀|=s−1 is odd and s is even. Consequently R₀ is exactly the fiber minus x, and all other R_i contain x. This also applies to every actual cross row: for a row in a long phase compare with R₀, and for a row in the short phase compare with two disjoint-off-x long residuals; a short residual cannot use the singleton x because it is disjoint from each long residual, and its difference from R₀ is phase-valued (through either long residual). Its size s−1 then forces the same fiber-minus-x choice. Changing the row at x by the normal to H toggles just its cross comparisons. It adds one error for each of the s rows of the short phase and removes one for each of the other 7s rows, decreasing the cost by 6s to M₀. Thus the odd branch is again a single-row edit, this time on the original optimal-half side.

## Why the count has no multiplicity

For an optimal mask its common fiber direction is a codimension-three subspace, and determines the named mask. The space of covectors annihilating that subspace has eight elements. The other q−8 each give a distinct edit at a fixed row (its value on row differences tells exactly which comparisons are toggled). To recover the edited row from its resulting mask, remove it: the remainder is a disjoint union of cliques. Removing any different row leaves the true edited vertex adjacent to points of different intact baseline cliques; those points are nonadjacent, giving an induced three-vertex path. There are seven unaffected baseline fibers each supplying half its points as edited neighbors, so deleting one wrong row cannot prevent this. The edited row is thus unique. Reinsert it into the one shortened clique to reconstruct the unique optimal mask. This establishes the product count.

The local read is another place where keeping the matched fiber chart matters. In the earlier [marked tiling doubling law](https://github.com/eliottcassidy2000/math/blob/08b987ef9b06730826a7913ff78a52a1207381cc/01-canon/theorems/THM-452-doubling-tiling-coset-law.md), fixed anti-diagonal and transverse bits similarly have different roles, but that theorem concerns reflection defects in a single tiling, not the present covector-minimum or its rigidity.

## Small construction replay

```js

function check(q){
 const s=q/8,w=s-1,parity=n=>{let z=0;for(;n;n&=n-1)z^=1;return z;};
 const base=(x,y)=>(x&7)===(y&7);
 const adj=(x,y,d)=>Number(base(x,y))^((x===w||y===w)?parity(d&(x^y)):0);
 let forms=0;
 for(let d=8;d<q;d++){
  let gain=0;
  for(let y=0;y<q;y++)if(y!==w)gain+=adj(w,y,d)-Number(base(w,y));
  if(gain!==3*q/8)throw Error('incorrect gain');
  // At least three intact old fibers meet the edited neighborhood at >=2 sites each.
  const groups=Array(8).fill(0);
  for(let y=0;y<q;y++)if(y!==w)groups[y&7]+=adj(w,y,d);
  if(groups.filter((v,i)=>i!==(w&7)&&v===s/2).length!==7)throw Error('failed star recognition');
  forms++;
 }
 if(forms!==q-8)throw Error(forms);
 return [q,forms];
}
console.log([64,128,256,512].map(check));

```
