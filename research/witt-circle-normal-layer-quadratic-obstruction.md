# The first lost circle layer detects exactly the nonquadratic normal motion

Extend [finite-precision DVR circle peeling](https://github.com/eliottcassidy2000/math/blob/39e7ac7fe2fadc80676ff075b7fa81f0de1be323/research/witt-circle-peeling-dvr-finite-precision.md) by retaining the first normal digit instead of discarding it. Let R be a DVR with uniformizer π, residue field k, and a,b≥1 with A=a+b. Work in an affine chart. For n≥A+2 marked sites (x_i,y_i) with distinct reductions ξ_i of x_i, assume y_i≡x_i mod π^e, e≥1. Put γ_i=(y_i−x_i)/π^e mod π. Write E_j for the subspace of k^n of evaluations of polynomials of degree at most j at the ξ_i.

The bank has A+1 unit Smith pivots. The number of remaining Smith exponents *exactly e* is the rank of
```
E_(A−2) --> k^n/E_A,    g |--> [ (γ_i g_i)_i ].
```
In particular *no* entry of its residual Smith profile has exponent e iff all γ_i are evaluations of one quadratic. These are precisely the first normal digits removable by a single integral near-identity projective change on the y-coordinate modulo π^(e+1). Arbitrary unrelated sitewise changes are not needed in that case, and cannot be replaced by a projectivity otherwise.

Proof. Use the integral section for restriction to y=x and the exact complementary columns (y−x)g as in circle peeling. The section has rank A+1 modulo π with image E_A. Divide the complementary evaluated columns by π^e and reduce mod π before pivot elimination: their images are γ times E_(A−2), because a degree-(a−1,b−1) polynomial restricts to a polynomial of degree at most A−2 on the diagonal, surjectively. Eliminating the section is thus precisely passing to k^n/E_A after division. This identifies the first residual layer and hence the exponent-e multiplicity.

For the vanishing criterion, use g=1 first: γ must be the evaluation of some polynomial H of degree d≤A. If d≥3 take g=x^(A+1−d), which is allowed. The product Hg has degree exactly A+1 and cannot agree at n≥A+2 distinct sites with a polynomial of degree at most A. Conversely quadratics multiply E_(A−2) into E_A. For geometric correction, a projectivity
```
y |--> ((1+π^e u)y+π^e v)/(1+π^e w y)
```
adds π^e(v+u y−w y²) modulo π^(e+1), since 2e≥e+1. Choose coefficients to subtract H; conversely any projectivity congruent to the identity at level e shifts by such a quadratic on this chart. The stated elimination compares the same named sites.

More generally let H be the unique interpolating polynomial of degree d<n for γ (take d=0 when γ is zero). If n≥A+d−1, there is no degree wrap for products Hg with deg g≤A−2, and the rank displayed above is min(A−1,max(0,d−2)). Thus the residue of a cubic normal mark creates exactly one new exponent-e direction, while a quadratic merely changes the circle chart. This is one local digit, not an integral height bound or cross-prime gluing.

## Exact first positive Smith depth from three anchors

Choose any three named sites. Their x-reductions are pairwise distinct, as are their y-reductions. There is a unique integral projectivity sending those three y-values to their three x-values, constructed by normalizing each of the two triples to 0,1,∞; the pairwise differences are units. Its reduction is the identity. Apply it to the y-coordinate everywhere (an integral column change with unit row rescalings). If all points then lie on the diagonal, the residual Smith rank is zero. Otherwise let e₀ be the least valuation of the remaining y−x differences. The normal vector at e₀ is nonzero and vanishes at the three anchors, so it cannot be quadratic. Hence e₀ is the least positive Smith exponent. Independently, e₀ is the highest precision to which any integral projectivity can simultaneously align all named sites: modulo any precision the distinct anchored triple still determines the projectivity, by the same normalization. Consequently e₀ is independent of the chosen three anchors. The rank formula above reads the number of Smith exponents attained at that first failing layer.
