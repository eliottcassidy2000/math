# Exact unrestricted seams at 16,384 and 32,768 rows

**16,384 rows: 16,769,024; 32,768 rows: 67,092,480.** All minimizers have eight parallel affine flats (dimension 11 and 12, respectively), with precisely the within-flat pairs bad. The first nonoptimal totals are bounded below by 16,770,402 and 67,093,040. These post-optimum lower bounds are not claimed attained.

Use the marked covector board, signed bad-fiber caps, parity, and matched optimal-half join from [the preceding note](https://github.com/eliottcassidy2000/math/blob/86e966ccf65ae7abb1caed32dce15556f2c7a18a/research/hardy_additive_seam_exact_8192_signed_quadratic_caps_20261213.md). Shannon independently obtained the same 8,192-row optimum and the signed-count recurrence; see [the signed polar counts](https://github.com/eliottcassidy2000/math/commit/3302158a54a2620486183bda81fb96e3a3d85236). The extra ingredient is the **post-optimum floor 4,190,926** from combining signed caps with Fermat's rectangle cancellation. This is the H to use for each nonoptimal half at 16,384, rather than the 4,190,456 from signed caps alone.

Assume no optimal half at 16,384 rows and M≤16,770,400. The half incidence ceiling gives m_d≤6696. The signed recurrence leaves the two bands [0,774] and [5753,6696]. The all-low case cannot pay the half-incidence lower bound. The [direction-code triangle inequality](https://github.com/eliottcassidy2000/math/blob/86e966ccf65ae7abb1caed32dce15556f2c7a18a/research/hardy_additive_seam_exact_8192_signed_quadratic_caps_20261213.md#recurrence-and-the-last-obstruction) makes the high set, with zero, a subspace: even the weaker 2·5753−8192>774 suffices. Counting total errors bounds its size to 1024 or 2048. Apply the [rectangle-cancellation degree bound](https://github.com/eliottcassidy2000/math/commit/27daec1316535c8882ed88331f9bede94e029e80) exactly as in the 8,192 proof. The two positive margins, after multiplying by the number of nonzero high directions, are 166,934,724 and 13,001,704,064. This rules out the entire no-optimal-half branch through 16,770,400. The matched join gives the optimum and its rigidity; in that branch the first positive gap is 6,144, so the rounded floor 16,770,402 applies to all nonoptimal boards.

Now use H=16,770,402 and r=15. The signed convex recurrence alone gives M≥67,093,040 when both halves are nonoptimal in every direction. In the branch with an optimal half the matched join gives the lower bound 67,092,480 and forces the eight parallel flats at equality. Its first positive gap is 12,288, so it cannot lower the 67,093,040 floor. The three-bit quotient with covectors [0,1,3,6,7,4,5,2] realizes both upper bounds. This is a finite calculation, not an all-rank argument.

## Exact replay

Append to the previous note's replay after removing its final test driver (the definitions through `bands` are unchanged).

```js
const r14=14,H14=4190926,B14=16770400;
const res14=bands(r14,H14,B14,model(r14).f);
if(JSON.stringify(res14)!==JSON.stringify({runs:[[0,774],[5753,6696]],sizes:[[1024,166934724],[2048,13001704064]]}))throw Error(JSON.stringify(res14));
const H15=B14+2,L15=floor(15,H15);
if(L15!==67093040)throw Error(L15);
for(const [r,expected] of [[14,16769024],[15,67092480]]){
 const q=2**r,t=q/8;
 if(8*t*(t-1)/2!==expected)throw Error("witness cost");
}
console.log({res14,H15,L15});
```
