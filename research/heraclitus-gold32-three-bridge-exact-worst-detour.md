# Exact worst detour for every three-gate bridge bank

[Hadamard](https://github.com/eliottcassidy2000/math/blob/60e533e23088578306b8d60b6a09bb7a48dac7a3/research/hadamard-gold32-three-gate-stochastic-order-break.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/d703ad13cfac3918b0857577cad6f10139772af6/research/gauss-three-bridge-gates-no-detour-versus-radius.md) contrast the zero-detour optimum with the far tail. Here is the sharp worst case for *every* bank of three distinct gates in the independent m-bit model, not just balanced and antipodal cases.

Write c for the number of constant columns and w=min(n₁,n₂,n₃), where nᵢ counts the columns on which gate i is the singleton. The maximum extra swap count is exactly

    2 floor((m+c+w)/2).

Thus the optimal worst case is 2 floor(m/2), the same as for two antipodes. A bank minimizes it iff c+w≤1 for even m or c+w=0 for odd m. Taking two antipodes and any third gate is one construction (c=w=0), but the criterion includes the non-antipodal equality cases.

Proof. Use the [face distance rule](https://github.com/eliottcassidy2000/math/blob/5319e8950e7b0be6469996bea07daed1ea9efdd5/research/heraclitus-gold32-bridge-erasure-hamming-face-law.md). Taking the worst face is the same as taking the worst vertex, since singleton faces are allowed and every other face contains a vertex. Complement coordinates so constant bits are zero and singleton bits are one. Put the target opposite all c constant columns. In singleton class i choose xᵢ ones. For X=Σxᵢ the i-th distance is c+X+nᵢ−2xᵢ. Order the class sizes a≥b≥w. The two distances indexed by a,b sum to at most 2c+a+b+2w. Hence the minimum of all three is at most c+w+floor((a+b)/2).

For equality use x_w=w, x_b=b and x_a=a−u, where u=floor((a−b)/2). The a distance is c+w+b+u; the b distance is no smaller by the choice of u, and the w distance is c+a+b−u, also no smaller because a−w−2u≥b−w≥0. Multiply by two to convert comparison distance to extra swaps. This is an abstract gate model, not a claim of trace realizations in higher dimensions.

Exact cross-check: enumerated all target counts 0≤xᵢ≤nᵢ for all 6783 valid ordered parameters (m,c,n₁,n₂,n₃) through m=18; maximum and formula agreed in every case. Valid banks require at least two nonzero singleton classes.
