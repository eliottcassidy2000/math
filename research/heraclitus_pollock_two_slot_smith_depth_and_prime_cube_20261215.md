# Pollock at two slots: why p² does not replace p³

For the tetrahedral and octahedral families use the centered cubics T(x)=(x³−x)/6 and O(x)=(2x³+x)/3 (tetrahedral x=n+1; octahedral x=n). At any prime p≥5 their coefficients are integral. For an integer target N write R_k(N) for the count of ordered pairs modulo p^k with f(x)+f(y)=N. This extends the repository's [two-slot local existence](../05-knowledge/results/carry_prime_axes_simplex_polygonal_local_global_pollock_20261208.md) and transfers its [higher-arity local coordinates](../05-knowledge/results/pollock_odd_local_depth_and_extrema_20261210.md) to the exact rank-two count. These are local counts, not bounds on the number of nonnegative summands in an integer identity.

## Exact critical-box count

Write f(x)=ax³+bx. Every mod-p pair with a nonzero partial derivative contributes 1/p to R_k(N)/p^k at all k: the one free lifting coordinate has p choices per additional digit. Critical coordinates exist exactly when c²=−b/(3a) has roots in F_p, in which case the roots lift to ±c in Z_p. Critical pairs are (c,−c),(−c,c) at center t=0 and (c,c),(−c,−c) at the centers t=±2f(c). For a critical pair and k≥2 its contribution is zero unless N≡t mod p². Otherwise put w=(N−t)/p², j=k−2 and normalize the rank-two count modulo p^j.

Near a critical coordinate c the Taylor expansion is exactly
```
f(c+x) = f(c) + (3ac)x²(1+x/(3c)).
```
For x∈pZ_p the principal square root of the last factor gives an invertible change of coordinate, also bijective at each finite precision (identity to first order and Hensel lifting). Removing p² leaves a nonsingular binary quadratic form. Opposite signs give a split form. Same signs give a split form if and only if −1 is a square. The two free top digits in the original critical box cancel in the normalization: each quadratic solution mod p^j has p² lifts to the two original coordinates inside the box.

- Split form uv: if e=v_p(w)<j, its contribution is (e+1)(1−1/p). If w=0 mod p^j, it is 1+j(1−1/p). Count the possible valuations of u; when w=0 the zero value of u contributes the last 1.
- Nonsplit form, equivalent up to a unit to the norm from the unramified quadratic extension: if e<j is odd the contribution is zero; if e<j is even it is 1+1/p. Divide by p^(e/2) and use the unit norm: it is surjective by lifting the finite-field norm, with each unit fiber of size (p+1)p^(j−1) at depth j. The removed powers of p cancel in the normalized count. For w=0 mod p^j the contribution is 1 for even j and 1/p for odd j, since both coordinates must be divisible by p^ceil(j/2).

At j=0 an active critical box contributes exactly one. That is the mechanism behind the older p,p³,p²qr comparison: **p² tests survival; p³ can distinguish the two quadratic types and reads the next p-digit.** Multiplication by independent q and r densities under CRT never recovers the omitted p-digit. At N=0, if critical roots exist, the mixed-sign boxes have true linear-in-depth growth, not a guessed fluctuation. At an exact nonsplit p-adic critical center the sequence instead alternates.

## Finite cutoff for any nonzero integer target

For T the nonzero centers have square 4/243; for O they have square −8/243. At any critical root p≥5 the two nonzero centers are separated by a unit; their distances to N have valuation equal to the valuation of the relevant discriminant factor when N matches that center mod p. The zero center uses v_p(N). Therefore the complete normalized count is already stationary from
```
k = 1+v_p(N(243N²−4))    for T,
k = 1+v_p(N(243N²+8))    for O.
```
If the product is a unit, depth one suffices. Neither product vanishes for a nonzero integer target. This is a finite local cutoff coming from a critical divisor, not a theorem that four or five integer summands suffice. Direct finite pair-convolution checks of the two box formulas at eight odd primes covered 564 target/depth cases.

## Scope of Pollock's variants

Five tetrahedra remains the open target catalogued in the [formal-conjecture statement](https://github.com/google-deepmind/formal-conjectures/issues/1780). [Brady's paper](https://doi.org/10.1112/jlms/jdv061) gives seven octahedra above exp(10^7), which is not a proof across the untested interval. The literal icosahedral and dodecahedral variants are false: 95 requires 15 icosahedral summands (the only positive sizes up to 95 are 1,12,48), and 79 requires 22 dodecahedral summands (sizes 1 and 20). [Basak–Dong–Saettone–Zaharescu](https://arxiv.org/abs/2608.08019) proved the corresponding corrected bounds globally. The local calculation above does not reprove those global results.
