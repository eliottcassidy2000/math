# Every slice relabeling is projective semilinear

Answer to the independent-relabeling question for the [punctured-plane compression](https://github.com/eliottcassidy2000/math/blob/403f3af32f0df0e313dcd5380e52fdedbd7772cc/research/ramanujan_project11_three_punctured_planes_all_field_nonlinear_incidence.md) and its [one-scalar transversal observer](https://github.com/eliottcassidy2000/absolute-shtuka/blob/64725071e21f390252ecc737e0c3b1b0e4858923/notes/project11-common-line-anisotropic-one-scalar-observer.md).

Let q≥4. Every bijection from the punctured affine plane F_q* × F_q to itself which sends collinear triples to collinear triples extends uniquely to a projective semilinear transformation preserving the unordered pair of omitted projective lines (the affine line a=0 and the line at infinity). Thus the apparently nonlinear individual slice maps are completely classified. In affine coordinates they are exactly the maps of the two types
```
(a,b) ↦ (c a^θ,     r b^θ + s a^θ + t),
(a,b) ↦ (c / a^θ,  (r b^θ + s a^θ + t)/a^θ),
```
where c,r≠0, s,t are arbitrary, and θ is a field automorphism. In particular q=5 has exactly 800 such relabelings. The inversion type is generally genuinely non-affine on the fixed affine chart; dropping it would miss valid geometric re-encodings.

## Proof

The full vertical fibres have q points, so their images are full lines, and injectivity makes these parallel. The only full lines in the punctured plane are vertical. Thus the map is (a,b)↦(f(a),g_a(b)). The images of the points (a,0) lie on a nonvertical line, so subtracting the affine function of f(a) given by this line normalizes every g_a(0) to zero. Write h_a for the normalized maps.

Fix two different nonzero fibre addresses a_0,a_1. Use t_a=(a−a_0)/(a_1−a_0) as source interpolation coordinate and T_a analogously for the image address. Every other retained fibre satisfies
```
h_a((1−t_a)x+t_a y) = (1−T_a) h_0(x) + T_a h_1(y).
```
Indeed the three input points lie on the same graph line for every x,y. Setting one variable at zero and then allowing both proves additivity of h_a and hence of h_0,h_1. Write r_a=t_a/(1−t_a), R_a=T_a/(1−T_a). Setting the two one-variable expressions equal gives h_0(r_a y)=R_a h_1(y). Fix one of these other fibres, with pair (r_*,R_*). Then
```
h_0((r_a/r_*)z) = (R_a/R_*) h_0(z).
```

The scalars c for which h_0(cz)=C h_0(z) for every z form a subfield (the map h_0 is additive and bijective; sums, products and nonzero inverses preserve the property). It contains at least q−3 distinct scalars r_a/r_*. For q≥7 this exceeds the size of any proper subfield, which is at most √q. At q=5 all additive maps are already scalar; at q=4 the six invertible additive maps are precisely b↦k b or k b². Therefore h_0=kθ in every case.

It follows that R_a=C θ(r_a) for some fixed C≠0. Consequently
```
T_a = C θ(t_a) / (1−θ(t_a)+C θ(t_a)),
h_a(b) = k θ(b) / (1−θ(t_a)+C θ(t_a)).
```
These formulas also give the original two fibres by substitution, using h_1(y)=h_0(r_* y)/R_*. Adding back the removed affine function gives one projective semilinear transformation (the two coordinates have the same linear denominator). Its first coordinate is a semilinear fractional transformation that permutes F_q*. On the projective line it therefore preserves the set {0,∞}, which simplifies the formula to exactly the two displayed types. Conversely these formulas are induced by projective semilinear transformations, so preserve the triples. Uniqueness follows from the interpolation formulas and the fact that the invertible additive map on a fibre determines its field automorphism and scale.

Each of the two types has (q−1)²q²·|Aut(F_q)| elements (including at q=4, where the second-coordinate fibre map distinguishes field automorphisms). This gives 576 at q=4 and 800 at q=5.

## What transfers to the transversal test

Each slice's inverse normalization is now a projective coordinate change, field automorphism, and possibly a reciprocal. After these separately known normalizations, two marked addresses agree exactly when the quadratic-extension norm of their difference vanishes. That is a relative witness on the prescribed marks. It does not say that a single *unnormalized* ambient quadratic works for independently relabeled slices, nor that the map preserves Witt incidence or the released pivot. The reciprocal option explains why a fixed unmarked scalar can be the wrong observable even though the underlying slice geometry is rigid.
