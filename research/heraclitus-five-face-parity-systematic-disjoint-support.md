# Five-face parity repair is exactly a four-disjoint-support obstruction

Extend [Erdős's five-face repair criterion](https://github.com/eliottcassidy2000/math/blob/f3ba072736f641b46bad03a7d3aafcadf225f3c6/research/erdos-five-face-integral-marks-xor-turan-repair.md), [Hardy's null-block bound](https://github.com/eliottcassidy2000/math/blob/8b2ee2fb79e98fcfa312e9e6c66b20c705a6f79d/research/hardy-five-face-universal-linear-parity-budget.md) and [Gauss's small-subset collisions](https://github.com/eliottcassidy2000/math/blob/c44825c5365013de68a19039a2c62b50db5f7764/research/gauss-five-face-parity-entropy-lower-bound.md). We count arbitrary binary parity rows appended to the existing affine lift, not arbitrary integral marks or two-sided projections.

Let M be the t×r parity-row matrix. A universal repair works iff the systematic graph C={(x,Mx): x∈F₂^r} has no four nonzero vectors with pairwise disjoint supports in all r+t coordinates. Indeed a normalized bad pentad has four disjoint nonempty coordinate types, and no row repairs it exactly when the four type-sum vectors have disjoint supports on the t new coordinates. Conversely any four nonzero graph vectors with disjoint supports have four nonempty disjoint information supports. Mark the corresponding coordinates by the four types and every other coordinate by zero. The original affine face is binary independent since all four types occur, while none of the added rows repairs its mod-three defect. This uses also disjoint vectors with nonzero check-coordinate support, unlike a witness built only from null blocks in the r original coordinates.

## Stronger universal lower bound
The parity-check matrix [M|I_t] on n=r+t positions gives 2^t possible subset sums. From any m remaining positions that have more than 2^t subsets of size ≤j, two of those subsets collide; their symmetric difference is a nonzero graph vector supported on at most 2j positions. Delete the support and repeat. A last block of t+1 positions always supplies a fourth vector. Thus any n and j₁,j₂,j₃ meeting the three binomial sum tests at lengths n, n−2j₁, n−2j₁−2j₂, and leaving t+1 positions, disprove universality.

In particular, for large t take n≥2.37t, and j_i the integer parts of (0.20315,0.22218,0.25868)t. The three decreasing lengths divided by t are at least 2.37,1.96370,1.51934, and the final residual is at least 1.00198t. All three entropy exponents m H₂(j/m) in units of t exceed one. These strict inequalities can be verified with integer powers: for (L,J)=(237000,20315),(196370,22218),(151934,25868), L^L>2^100000 J^J(L−J)^(L−J). The elementary bound binom(m,j)≥2^(m H₂(j/m))/(m+1) absorbs rounding and the polynomial factor; if actual n is larger, only use a subset of ceil(2.37t) positions. Hence a universal bank needs **at least (100/137−o(1))r ≈ 0.729927r added parity rows**. The previous union bound remains an upper bound; we are not claiming equality.

## The first small jump: 1 row through six bits, then 3 rows at seven bits
For t=1, the all-ones check on r+1 coordinates gives maximal disjoint packing floor((r+1)/2). Thus r=4,5,6 use one row (and zero rows cannot repair the original J₄−I₄), and one row cannot work for r≥7. With t=2, remove zero check columns for a worst-case upper bound: replacing a zero column by any nonzero label cannot increase packing, because a zero-sum set using the new label can be replaced by the old zero singleton. There are then three types with counts n_i. Equal pairs give Σ floor(n_i/2) circuits. If n≥9 and the sum of floors is only three, all three n_i are odd and the three leftovers form a fourth zero-sum circuit. Hence two rows cannot handle seven original bits.

At seven bits a three-row bank with binary column labels [6,5,3,4,4,4,4] works. Exhaustive certificate (every normalized type assignment, not just all singleton supports):
```js
let count=0, M=[6,5,3,4,4,4,4];
for(let j=0;j<5**7;j++) {
 let i=j, found=0, v=[0,0,0,0];
 for(const x of M) {let a=i%5;i=Math.floor(i/5);if(a){found|=1<<(a-1);v[a-1]^=x;}}
 if(found!==15)continue;
 if(!v.some((x,i)=>v.some((y,j)=>i<j&&(x&y))))throw Error("unrepaired");
 count++;
}
if(count!==25200)throw Error("census");
```
This is an exact transfer from the mark problem to a support-packing problem; it supplies neither an absolute shtuka nor an unrestricted lattice mark bound.
