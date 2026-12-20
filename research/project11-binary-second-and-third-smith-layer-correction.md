# Corrected second and third Smith layers for one odd and one even shift

The claimed second-layer count in [Euler's binary note](https://github.com/eliottcassidy2000/math/blob/f2609cd6342625ef6743b1980e3334a2c5684a91/research/euler-project11-binary-second-smith-layer.md) misses an interior family of columns. For one odd shift and one even shift of depth s over Z₂ in degree <N, the counts of factors of valuation s,s+1,s+2 are exactly
```
floor(N/4),
floor((N+2)/8) + 1[N≡3 mod 4],
floor(N/4) + floor((N+6)/16) + 1[N≡5 mod 8].
```
The first mismatch in the second count is N=6, s=1, where the full Smith list is (1,2,3,4). In particular the second layer does not live only at the unfinished final pair. The extra family is already visible at column e=5, where the superdiagonal e(e−1)(e−2)/2=30 is 2 modulo 4.

## Unit elimination in the normalized matrix

Strip the odd-step unit and reduce the even translation to 2^s times differentiation up to a commuting integral unit, as in the cited note. This is valid at all s≥1: the coefficients h^j/(j+1)! of Δ_h/(h∂) are 2-integral for v₂(h)≥1, and the operator has diagonal one and nilpotent off-diagonal part. Hence normalize to s=1 and divide out 2. In the monic falling-factorial basis the normalized matrix has
```
column e: e(e−1) at row e−2,
          e(e−1)(e−2)/2 at row e−3.
```
At e=4j+3 the latter entry is a unit at row 4j. Clear its row and column. When the pair exists, column e−1=4j+2 acquires at row 4j+1 the exact value −2(e−1): this is minus the product of the two incident diagonal entries divided by that unit pivot. It also retains its old superdiagonal at row 4j−1. The unit pivots use disjoint rows and columns and do not interfere with even or odd columns outside those pairs.

After this step the residual valuation-one entries are precisely the superdiagonals of columns e≡5 mod 8, and the diagonal of the unpaired last column e≡2 mod 4 if present. All have distinct rows and columns. In particular the e≡5 mod 8 entries lie in rows 2 modulo 4, not in rows cleared by the first pivots. This proves the second count. At N=6 before elimination the normalized nonzero block is
```
[2  3  0  0]
[0  6 12  0]
[0  0 12 30]
[0  0  0 20].
```

## Read the next layer after the second pivots

The second pivots alter surviving entries only by multiples of 8. For an interior pivot e≡5 mod 8, its only other entry is its diagonal of valuation two, and its pivot row's other entry is the diagonal of column e−1, also of valuation two. Their product divided by the valuation-one pivot has valuation three. The unpaired last-column pivot has no other remaining entry in its pivot row. Thus after dropping these rows and columns, the next layer is the rank of the old residual after division by 4 modulo 2.

Group the surviving columns as A_j=e=4j+2 from complete pairs, B_j=e=4j+4 and C_j=e=4j+5. Name rows R_j=4j+1, S_j=4j+2, U_j=4j+3 whenever present. The valuation-two incidence is exactly:
- A_j meets R_j, and also U_(j−1) if j is odd. Its R_j marks are distinct, so the A_j are independent.
- B_j is zero in this layer unless j is even, when it meets R_j and S_j. If C_j exists, the second pivot removes S_j, leaving just the same R_j as A_j (for this even j). If C_j does not exist, the pair is at the terminal cutoff and B_j supplies one extra direction exactly when N≡5 mod 8.
- A surviving C_j contributes a new S_j exactly when j≡1 mod 4, corresponding to e≡9 mod 16. Its diagonal at U_j has valuation above two; the C_j with a valuation-two diagonal have already been removed as pivots.

All new S_j marks just listed are distinct and outside the supports of the retained A_j. This gives the third count. The zero-dimensional small cutoffs N<3 agree with the formulas. The result was also checked with [Shannon's full bidiagonal matching rule](https://github.com/eliottcassidy2000/math/blob/b87a6f21c1a9da96f6efcfc29ddf8bfd4c1fbb15/research/shannon-project11-mixed-binary-translation-smith.md) at the sample cutoffs.

The same issue of an interior marked term appears in [the two-step run determinant](https://github.com/eliottcassidy2000/math/blob/2987cb08fe6ea67d5b1d27c215cc8ca18df4e1f6/research/project11-two-even-steps-full-mixed-smith.md), [the two-Jordan Pascal overlap](https://github.com/eliottcassidy2000/math/blob/2ce0386602f1410d3408b8ad61327011f32c8eeb/05-knowledge/results/shannon-witt-two-jordan-pascal-smith-20261220.md), and [the marked residue-tree precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005). This corrects the ordinary binary polynomial atlas only; it does not establish higher Witt gluing.
