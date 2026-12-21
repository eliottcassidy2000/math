# An eight-degree gap below the switching star

All statements are conditional on Moore-57 and maximum cocliques. A comparison neighbor switches a projective plane in the 2-(400,8,1) design of the coclique. Use [Hadamard's plane converse](https://github.com/eliottcassidy2000/math/blob/f32b9c7b0128ad686396bc13884578a14e0c8e0a/research/hadamard-moore-coclique-perfect-code-plane.md) and [Cauchy's line law](https://github.com/eliottcassidy2000/math/blob/bc8cb094674ffbaeb7fbe3a7b32164da98f36efa/research/cauchy-moore-coclique-plane-intersections-295.md). The latter gives a local fact: every ambient block line not contained in a switching plane meets it in exactly one point. Indeed its vertex has one shell neighbor in the switching code, and the switched coclique requires eight neighbors total. So the old block must lose exactly one neighbor when the plane is removed.

Let m be the number of switching planes and d=400−m. Let B be their point-incidence matrix, H=49I+8J on the 400 point coordinates, K=H−BᵀB, and a=57·1−Bᵀ1. As in the [one-to-three row completion](https://github.com/eliottcassidy2000/math/blob/52871c784e6b056d818ed553e60d924eecec3bc1/research/hardy-moore-closest-coclique-no-degree-399.md), K is integral, entrywise nonnegative, and KH⁻¹K=K. Also K1=57a and diag K=a. Substituting H⁻¹=(I−8J/3249)/49 gives the exact identity
```
K² = 49K + 8aaᵀ.
```

## Any single unit deficit forces an unlisted plane

If a_i=1, row i of K sums to 57 and its squares sum to 57 by the identity. Hence this row is binary, with 57 ones. Call its support Z. It has intersection size 8 with every listed plane: BK=8·1 aᵀ, obtained by multiplying K by B and using BBᵀ=49I+8J. So Z is not already listed.

For an ambient block line ℓ let b count the listed planes that contain both i and the whole line. The sum over j in ℓ of (BᵀB)_ij is r_i+7b, where r_i=56: every listed plane through i contributes either 1 or 8 by the local line fact. If i is off ℓ, the corresponding row sum of H on ℓ is 64, and |Z∩ℓ|=8−7b. If i is on ℓ, the row sum is 113, and |Z∩ℓ|=57−7b. In either case the result is congruent to 1 mod 7 and lies in [0,8]; it is 1 or 8. Thus Z is line-closed, giving a projective plane and a genuine additional comparison neighbor. Contradiction. This unit-deficit exclusion did not assume a small d.

## Consequence of the deficiency moments

As in the earlier completion, Σa_i=57d and Σa_i²=49d+8d². The number of unit deficits is at least Σa_i−Σa_i(a_i−1)=d(65−8d), because entries a_i≥2 contribute nonpositively to this difference. For 1≤d≤8 this is strictly positive.

Therefore degrees **392 through 399 are all impossible**. Every component other than a [degree-400 switching star](https://github.com/eliottcassidy2000/math/blob/b06bb75fd43ec81757fc05b8e702c98d78cbd7a1/research/hardy-moore-projective-coclique-component-star.md) has maximum degree at most 391. The argument does not rule out 391 or the ambient Moore graph.
