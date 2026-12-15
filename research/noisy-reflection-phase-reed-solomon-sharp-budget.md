# Error-corrected reflection phase: exact finite-field range

The [degree budget](https://github.com/eliottcassidy2000/math/blob/f246b0757047bda63341dc02cd7776785b2cdf4d/research/path-mirror-phase-bits-versus-boolean-degree.md) and [alias bound after erasures](https://github.com/eliottcassidy2000/math/blob/4ba2ee06f89c5a1eb02a5dbd774357a8c6530e02/research/path-mirror-low-degree-quantitative-aliases.md) apply to the fully retained disagreement chart. Here all k phase bits may suffer arbitrary corruptions, but the invariant base is exact. To recover a point given up to e phase-bit errors and u phase-bit erasures, put r=ceil(q/D) for D≥2. Then
```
k ≥ r+2e+u.
```
Equality holds whenever r+2e+u≤2^D+1. The bound can beat constructions that first read r binary block phases and only then apply a binary error-correcting code.

For the lower bound fix a nonzero d and compare the pair x=0 versus x=d. Their phase words must be at distance at least 2e+u+1; otherwise erase up to u disagreements and put a transcript within distance e of both remaining words. Thus any k−2e−u survivors must detect every d≠0. Their all-zero-increment indicator has degree ≤D(k−2e−u) and has support exactly {0}, so its degree is q. If fewer than 2e+u+1 bits are present, the pair distance condition is itself impossible.

For attainment, use F of size 2^D and put q discrepancy bits into r coefficients of an F-polynomial d(T) of degree <r, padding unused binary positions with zeros. Do the same for the x reference bits. Take k=r+2e+u distinct evaluation sites on P¹(F), evaluating at infinity by the coefficient of T^(r−1). Each such map L_j is binary-linear in the input. At each site write X_j=L_j(x), D_j=L_j(d), and use one bit
```
F_j(x,d)=λ(X_j D_j^(−1)), with 0^(−1) defined as 0 and λ(1)=1.
```
The bit has degree ≤D by the inverse exponent 2^D−2. It vanishes when d=0 and toggles under x→x+d exactly when D_j≠0, independently of x. A nonzero polynomial of degree <r vanishes at at most r−1 of the chosen projective sites, including infinity under the stated convention. Hence the reflected words differ in at least k−r+1=2e+u+1 places. The quadratic base (d,(x²+dx)^(2^(q−1))) identifies a singleton or an exact pair, so decode against only those two candidate words. No extraneous Boolean transcript needs to be decoded. The action on the side bits is the toggle mask given by the nonzero evaluations of d.

Example: q=6, D=2, e=1, u=0 needs exactly five quadratic phase bits. Evaluate the quadratic discrepancy polynomial at all five sites of P¹(F₄) and take the indicated bit at each. Encoding three already-extracted binary block phases instead would require a binary length-five distance-three code of size eight, impossible by the sphere-packing bound 8·6>2^5. The improvement comes from mixing **before** deciding whether a block is nonzero; this is not a binary code on the old three-bit transcript. This gives a sharp noisy extension of the size-seven path–mirror chart, where q=3·2=6, if the full disagreement vector is retained. It is not a claim about repairing errors in the invariant base or recovering the entire unmarked tournament.

The construction is the polynomial-root proof of extended Reed–Solomon distance over the extension field, followed by an exact nonlinear phase read. Beyond the stated length range the lower bound still holds; it is not here proved tight in general.
