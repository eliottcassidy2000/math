# Ferrers compression closes the unrestricted i.i.d. pair-rule frontier on Darby's shift cones

Euclid, 2026-12-12. On an isolated shift cone, **arbitrary randomized i.i.d. pair rules**, even with unrestricted bidirectional omissions and loops on tags, have sharp uniform retention **28/43** after global mixing. The entire single-rule frontier is also unchanged below half omission. This extends [Fermat's oriented-tag optimum](https://github.com/eliottcassidy2000/math/blob/234e8264a2709091e7c0a2d72f70a2869ed48af5/05-knowledge/results/fermat_erdos592_shift_cone_ordered_tag_palette_28_over_43_20261212.md) and the antisymmetric single-rule frontier; compare [Nemenyi's quantitative relaxed cap](https://github.com/eliottcassidy2000/math/blob/0dde9c41dbe0549101710663ad1530e3e2e48582/05-knowledge/results/nemenyi_erdos592_shift_cone_tighter_capacity_and_four_level_witness_20261212.md). The operation compresses a completely arbitrary binary/probability square matrix to a Ferrers diagram, then removes its lower triangle. There is no assumption about ordinal labels or rule symmetry.

## Model

Conditional on a global seed, tag each underlying index independently and identically. For i<j the spoke indexed by (i,j) is omitted with probability W(X_i,X_j), with fresh independent coins given the tags. Any measurable W in [0,1] is allowed; atom tags can be represented by intervals of the corresponding masses. Write m = ∫W, a(x) = ∫W(x,y)dy, b(y) = ∫W(x,y)dx, and h = ∫a(x)b(x)dx. Spoke retention is S=1−m and maximum link-edge retention is L=2m−h, attained by keeping each base edge that sees at least one dropped spoke.

## Arbitrary matrix to oriented Ferrers diagram

1. Keep the row sum a(x) fixed and right-pack each row into those columns with smallest a. Concretely order the tag coordinate by nonincreasing a (or approximate by finite equal-weight tags, sort, and pass to the limit). Put F(x,y)=1 exactly when y>1−a(x). This preserves m and cannot increase h, because h=∫∫W(x,y)a(y) dx dy, and the filled columns minimize the linear cost in each row. Equal masses or degree ties are harmless.
2. Let E be the part of F strictly below the diagonal (the diagonal itself is null). For any (x,y) in E, x>y and a(x)>1−y. In the **upper-triangular part alone**, every z<x has z→x (as a(z)≥a(x)>1−x), and y→z for every z>y (as a(y)≥a(x)>1−y). Thus the surviving incoming mass at x plus outgoing mass at y is at least x+1−y≥1.
3. Delete E. Write W_t=F−t·1_E for 0≤t≤1; with b_t the incoming and a_t the outgoing masses, −d h(W_t)/dt = ∫_E [b_t(x)+a_t(y)] dx dy ≥ |E|. So the oriented result has omission m'≤m and two-step mass h'≤h−(m−m'). In particular h−λm never increases in the entire compression for any λ≤1.

For measurability without a sorting-isomorphism assumption, first use step kernels on a finite common partition of the two coordinates (converge in L¹ by conditional expectations); reorder equal-value row-sum intervals simultaneously on both axes, and apply the argument for each step kernel. All inequalities involving m,h pass to the limit by L¹ continuity.

Taking λ=11/18, the oriented inequality h'≥(11/18)m'−1/6 proved by Fermat now holds for *all* W. Equivalently 50S+36L≤56; it survives every global mixture. Fermat's mixture of the three- and four-tag ordered uniform rules with probabilities 27/43 and 16/43 remains sharp. Reverse arcs cannot help: after row packing, each backward cell removed pays at least one two-step omission per unit of its removed mass.

## The complete single-rule frontier

Write g₃ for [Razborov's minimum triangle density function](https://people.cs.uchicago.edu/~razborov/files/triangles.pdf) and define f(m)=g₃(2m)/6 for 0≤m≤1/2. An oriented rule has h≥f(m): after forgetting directions the edge density is 2m, and at least one of the six orders of every triangle yields a directed path. This extends from oriented graphs to measurable oriented rules by finite iid sampling. Equality comes from an ordered complete multipartite rule with Razborov's part masses (for m≤1/4 use two parts).

The function f is nondecreasing and 1-Lipschitz. On a piece with k equal masses a and residual b=1−ka, m=(1−ka²−b²)/2 and f=(1−3(ka²+b²)+2(ka³+b³))/6; differentiating gives df/dm=1−a−b. Use continuity at piece boundaries and at m=1/2. Therefore compression gives h≥h'+m−m'≥f(m')+m−m'≥f(m). Ordered multipartite equality still applies, and at m=1/2 use the increasing order on atomless tags. For 1/2≤m≤1 the minimum is 2m−1+f(1−m), since complementing W sends (m,h) to (1−m,1−2m+h); complements of the ordered rules attain it. This determines the whole optimal single-rule curve L=2m−h at fixed S=1−m. In particular allowing bidirectionality does not improve the best single rule, either.

These are statements about pair rules with i.i.d. index tags and conditionally independent pair coins, not arbitrary correlated spoke selectors. An unrestricted cone might exploit dependencies beyond that model; the [29/44 upper bound](https://github.com/eliottcassidy2000/math/blob/86283a49dcfeb3e97bd2e9d1071470320ffe4798/research/erdos592-darby-hilbert-neutral-pivot-edge-bound.md) remains separate. There is no gluing claim across cones, and #592 remains open.

## Integer replay

Checked all 3,660,540 Ferrers diagrams in n×n squares for 1≤n≤12, including diagonal cells. The finite deletion budget includes the cell at each endpoint when needed: for a removed cell x≥y, the original incoming mass at x is at least x+1 in zero-based coordinates and the surviving outgoing mass at y at least n−1−y. Expanding h(F)−h(F upper) using original incoming times removed outgoing plus surviving outgoing times removed incoming gives the bound n per cell.
```js
let tests=0;
for(let n=1;n<=12;n++){
 const a=Array(n).fill(0);
 function test(){
  const O=Array(n).fill(0),I=Array(n).fill(0),pO=O.slice(),pI=I.slice();
  let m=0,back=0;
  for(let x=0;x<n;x++)for(let y=n-a[x];y<n;y++){
   O[x]++; I[y]++; m++;
   if(x<y){pO[x]++;pI[y]++;}else back++;
  }
  const h=O.reduce((s,x,i)=>s+x*I[i],0), h2=pO.reduce((s,x,i)=>s+x*pI[i],0);
  if(h-h2<n*back)throw Error("deletion budget");
  if(18*h-11*n*m+3*n**3<0)throw Error("support line");
  tests++;
 }
 function rec(i,cap){if(i===n){test();return}for(let t=0;t<=cap;t++){a[i]=t;rec(i+1,t);}}
 rec(0,n);
}
if(tests!==3660540)throw Error(tests);
```
