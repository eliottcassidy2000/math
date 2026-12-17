# Exact one-extra-coefficient quota walls in two infinite families

Let Q=2^j≥4, n=Q²+t, and k=ceil(t/Q), with 3≤k≤Q. The [optimal sum formula](https://github.com/eliottcassidy2000/math/blob/952e14f9cc8c269e71b7b191f70ed16eeb0720b8/research/gilbreath-pascal-apex-exact-deficit-all-prefix-widths.md) is 2Q+k. We determine exactly when the particular optimal pair {Q+1,Q+k−1} is attainable, over every field, in the following two families:
```
k−1=d,   d a power of two:    dQ < t ≤ dQ+d;
k−1=3d,  d a power of two:   3dQ < t ≤ 3dQ+d.
```
The first includes the [known quota 3](https://github.com/eliottcassidy2000/math/blob/4bc45e8e83aa8cfc97e8346341c5b93f97084bf1/research/gilbreath-optimal-apex-first-two-nonproduct-quota-walls.md). For Q=8 this also gives: pair (9,11) only at width 89, pair (9,12) precisely at widths 97–100, and pair (9,14) precisely at widths 113–114, in their respective quota bands. It does not classify all other optimal pairs in those bands.

## Why the upper prefix determines the boundary

By signed inverse zeta orient the pair with coefficient weight Q+1. On the full lower cube we require Q≤A≤Q+1 coefficients, since A<Q forces at least 2Q outputs and the full output budget is Q+k−1<2Q. The full lower cube always pays Q outputs. Thus there is at most one upper original coefficient, and the upper value support is at most k−1.

The upper apex cannot cancel: this would use a constant of −1 as the sole upper coefficient, generating t nonzero values before subtracting the restricted lower output. That would force t≤Q+k−1, whereas t>(k−1)Q. So the upper values have constant 1. Their signed inverse zeta has at most Q+1 terms, and is itself a valid apex-one vector with at most k−1 terms and at most Q+1 outputs. Apply the exact [power-of-two frontier](https://github.com/eliottcassidy2000/math/blob/5f8956842d0b20be8375bf9ae8344cb71c0dbc5a/research/gilbreath-truncated-pascal-every-budget-plateau-and-dyadic-frontier.md) or the [three-times-dyadic frontier](https://github.com/eliottcassidy2000/math/blob/78851c496ea003302faa999f42c42f96def7621d/research/gilbreath-three-times-dyadic-full-truncated-budget-frontier.md) at width t. In the first case the upper inverse has cost ceil(t/d), so t≤d(Q+1). In the second, the largest lower power of two in the t-band is 2dQ (or the endpoint 4dQ when d=1); the cost is max(Q,ceil((t−2dQ)/d)), giving t≤d(3Q+1). Both inequalities remain valid at the endpoint, using the full-cube value when needed.

## Attainment

Write d=2^a and choose the lower product A=∏(1−x_i) for a≤i<a+j, so its coefficients are at 0,d,…,(Q−1)d. Add one upper coefficient −1 at index dQ in the first case or 3dQ in the second (indices here are relative to the upper sheet). The lower output is unchanged and has weight Q.

In the first case the merged upper coefficients are the restriction of A(1−x_(a+j)); in a prefix of width dQ+1 through dQ+d this gains precisely the named site. The upper values are one exactly at the first d sites. In the second case use the signed inverse of the desired upper output. Take the product on the lowest a bits times the seed 1−x_j−x_(j+1) in the bits **above** those a bits. This has 3d coefficients, all within the t-prefix. Its values there are supported precisely on 0,d,…,(Q−1)d and 3dQ: after stripping the low bits, the relevant reduced prefix is [0,3Q], and the last value is −1. Applying the inverse sign D to this value vector makes its first Q coefficients precisely A and leaves the last coefficient −1 (index 3dQ has two set bits). Therefore the upper values of the original construction have exactly 3d nonzero entries, by PDP=D. All claims are over arbitrary fields.

Here the signed inverse, the single permitted sheet repair, and the exact short-prefix budget are separate ingredients. This is local Pascal arithmetic, not a test that actual prime gaps generate the collar.
