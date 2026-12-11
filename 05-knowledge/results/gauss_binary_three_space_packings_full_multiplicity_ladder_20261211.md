# Exact binary three-space packings at every point capacity

This takes the next annihilator dimension after [Hadamard's binary line ladder](https://github.com/eliottcassidy2000/math/commit/8575f999) and extends [Shannon's divisibility and Singer construction](https://github.com/eliottcassidy2000/math/commit/6ab04be4c5ef2a07d4a6e7308e6e1c45a1f1d7e8). Repeated subspaces are allowed, as repeated normalized branch maps are legal in the split gluing problem.

Let r≥3 and λ≥1. Pack three-dimensional vector subspaces of F₂^r with each nonzero point covered at most λ times. Put b=λ mod 7. The exact maximum is

    (λ(2^r−1) − H) / 7,

with the following hole mass H:
 
| r mod 3 | b=0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 1 | 0 | 8 | 16 | 10 | 4 | 12 | 6 |
| 2 | 0 | 10 | 6 | 16 | 12 | 8 | 4 |

Only λ=1 in the last row is exceptional: H=24 at r=5 and H=17 for r≥8. Thus the capacity distinguishes an actual one-fold partial spread, where holes must be simple, from a higher-multiplicity packing with the same residue modulo seven.

## Upper bounds by divisible residuals

Let the deficit at each point be its unused capacity. The resulting nonnegative point multiset is 4-divisible: every hyperplane misses a multiple of four deficit incidences because it misses either zero or four points of each selected three-space. Its size satisfies H≡λ(2^r−1) mod 7. A 4-divisible binary multiset has no sizes 1,2,3,5,9. The first three are below four. For size 5, some linear functional has weight 4 (otherwise all are zero), and for size 9 some has weight 8 (the average weight is 9/2). The residual outside the support of a chosen nonzero word is 2-divisible, since the weight identity for that word and any other word makes the residual weight a multiple of two. Each stated case would leave a single point. The first table values are the smallest nonnegative masses satisfying the residue and these exclusions.

For λ=1 at r≡2 the candidate H=10 is also impossible. A weight-eight functional is forced by the mean, leaving a 2-divisible residual of size two. Its points would have to coincide, impossible for simple holes. At r=5 any two three-spaces intersect, so only one is allowed. At r≥8 the next permitted mass is 17.

## Seed packings and the extension step

When 3 divides r, the one-dimensional F₈ subspaces of F_(2^r) form a spread. When r is 1 or 2 modulo three, one full cyclic orbit of a three-space is 7-regular: its scalar stabilizer is F₂* because its subfield degree divides both r and 3. This allows adding seven to λ, with the *same* hole mass. The remaining constructions use small binary cores.

At r=4 the three-spaces are hyperplanes; think of their nonzero normal vectors. For capacities 1 and 2 take one and two copies of one hyperplane. For capacity 3 take the five normal vectors e₁,e₂,e₃,e₄,e₁+e₂+e₃+e₄: each nonzero input has at least two nonzero reads. For capacity 4 take the eight normals in an affine hyperplane not through zero, so a nonzero input has at most four zero reads. Add a single hyperplane for capacity 5. For capacity 6 take all 15 hyperplanes except the three normals on one projective line: every input loses at least one zero read. These give 1,2,5,8,9,12 hyperplanes respectively, as required.

At r=5 the exact certificates below give sizes 8,11,21,26 for capacities 2,3,5,6. Double the capacity-two list for capacity four. For capacity eight combine the capacity-two and capacity-six banks: their 34 spaces give the claimed H=10, and the seven-regular orbit then covers every higher λ≡1 mod 7. The only cap-one seed not already discussed is [El-Zanati et al.'s explicit 34-space partial spread in binary rank eight](https://bpb-us-e2.wpmucdn.com/about.illinoisstate.edu/dist/3/176/files/2019/10/3spread.pdf#page=4), which has 17 holes and is the known exception to the elementary recursive seed.

To pass from dimension n to n+3, write the new space as F_(2^n)⊕W, where W is a three-space in F_(2^n). All 2^n graphs of x↦ax, a in F_(2^n), cover every point outside the first summand exactly once and leave the first summand untouched. Repeat those graphs λ times and insert the old packing in the first summand. The hole mass stays fixed. This proves the whole table without assuming that the raw counting bound rounds correctly.

## Consequence for the four-omission seam

At λ=3 the capacity for annihilator dimension three is now exact for every branch rank. For rank-three branches at quotient rank six there are 27 available branches, from three full passes of the binary six-space spread. Quotient rank seven (annihilator dimension four) cannot reach 24 branches: its naive bounds at 25 and 24 would leave a nonnegative 8-divisible binary hole mass of 6 or 21. Size 6 is below eight. At size 21 the average forces a weight-sixteen word, whose residual is an impossible 4-divisible multiset of size five (by the same residual calculation). Therefore branches 24–27 give exact hidden length 6c. This supplies the rung immediately before Shannon's published 5c, 4c, 3c tail. It does not determine the exact packing capacity for four-spaces in rank seven below that upper bound.

## Why the standard rank-seven lifted frame stops at 21

The published point-packing comparison lists 21–23 at this small parameter (see [Etzion–Kurz–Otal–Özbudak, Table 11](https://epub.uni-bayreuth.de/id/eprint/4470/1/SubPack_rev.pdf#page=31)). The following is a sharp restriction of the construction, not a global upper bound. Write the seven-space as U⊕W with dimensions 3 and 4, and let W=F₁₆. For a fixed surjection P:W→U use all 16 four-space graphs of w↦P(aw), a∈F₁₆. They cover each point outside U exactly twice and none inside it. This particular frame extends to exactly 21 blocks at point cap three, but cannot extend to 22.

For attainment choose five disjoint two-spaces W_i forming a spread of W and any five distinct planes U_i in U. Adjoin U_i⊕W_i. Outside U they are disjoint; inside U even all seven planes cover any point just three times.

For impossibility suppose at least six more blocks are added. Any two four-spaces in the seven-space intersect, and their outside-U points must be disjoint since only one unit of capacity remains there. Hence their intersections with U meet pairwise. If one intersection with U were a line, that line would be in every added block, violating cap three; dimension zero is also impossible. Every added intersection with U therefore has dimension at least two. Among six it cannot have dimension three, since one three-space and five two-spaces would use 22 incidences in the seven points of U, above capacity 21. So six added blocks would give six (possibly repeated) Fano lines in U with cap three.

Such a six-line bank actually has no repeats. Set ε_ℓ=1−m_ℓ with m the line multiplicities. Then Σε=1 and the point deficits h have total 3. The Fano incidence identity gives Σ_(p on ℓ) h_p = 1+2ε_ℓ. If a line is repeated, ε_ℓ≤−1 would give a negative sum, impossible. Distinct intersection planes in U have the property that any two of their affine cosets in U meet. Thus whenever two added blocks have a common nonzero projection point in W, the corresponding affine slices in U would meet, giving an outside-U collision. Their projections are therefore pairwise disjoint two-spaces in W. There can be at most five. This excludes six added blocks and explains why a different starting frame is needed to reach 22 or 23.

## Rank-five exact seed replay

An integer bit label is the corresponding coordinate vector in the binary five-space. Each triple listed is a generator basis, not its point list. The assertions check independence and the full labeled cap.

```js
const assert=require("node:assert/strict");
const bases={"2":[[1,2,8],[9,18,20],[5,10,16],[17,2,12],[4,8,16],[1,18,4],[17,26,28],[21,22,24]],"3":[[9,2,28],[9,10,28],[1,4,24],[17,18,20],[13,6,16],[18,4,8],[1,2,16],[1,10,20],[5,2,8],[9,26,20],[7,8,16]],"5":[[25,10,28],[17,10,12],[1,6,8],[17,4,24],[2,8,16],[2,4,16],[1,2,24],[21,22,24],[1,8,16],[5,10,16],[25,18,12],[5,22,8],[25,18,4],[17,10,12],[9,2,28],[3,4,16],[1,18,28],[17,26,20],[3,20,8],[1,2,4],[9,26,20]],"6":[[17,10,28],[2,4,24],[1,10,4],[6,8,16],[19,20,24],[17,2,20],[3,12,16],[17,18,20],[17,18,4],[9,14,16],[25,10,4],[21,22,8],[21,22,24],[9,18,12],[1,6,8],[25,18,20],[17,2,8],[5,10,16],[1,2,28],[1,20,24],[9,2,4],[5,18,24],[1,20,8],[9,2,16],[19,4,8],[1,12,16]]};
for(const [cap,L] of Object.entries(bases)){
 const w=Array(32).fill(0);
 for(const [a,b,c] of L){
  const V=[a,b,c,a^b,a^c,b^c,a^b^c];
  assert(new Set(V).size===7&&!V.includes(0));
  for(const x of V)w[x]++;
 }
 assert(Math.max(...w)<=Number(cap));
 assert.equal(L.length,{2:8,3:11,5:21,6:26}[cap]);
}
console.log("All four seed lists passed.");
```
