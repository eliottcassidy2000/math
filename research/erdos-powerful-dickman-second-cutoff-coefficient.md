# Second-order Dickman cutoff loss detects shared exposed faces

Extend the [first cutoff codimension law](https://github.com/eliottcassidy2000/math/blob/46a0969cbbc2239b25d9b1c43b2a4ca5e21e0840/research/gauss-powerful-face-general-dickman-onset-codimension.md). Let F be the compact optimal face, let M be the largest active prime scale, and put h=M−η. For marked active functions a_i attaining M define D_i=M−a_i and c_i=codim{D_i=0}, with c=min c_i. For those with c_i=c write their cap volumes as A_i h^c+B_i h^(c+1)+O(h^(c+2)); for c_i=c+1 keep A_i. For each i<j with a **common exposed face of codimension c**, define
```
J_ij = lim_(h↓0) h^(−c−2) E[(h−D_i)_+ (h−D_j)_+].
```
The remaining pairs make no contribution at that order. Then the first two terms of the retained-constant loss are
```
1−F_cut(M−h) =
 [Σ_{c_i=c} A_i / (M(c+1))] h^(c+1)
 + [ (Σ_{c_i=c} B_i + Σ_{c_i=c+1} A_i)/(M(c+2))
     + Σ_{c_i=c} A_i/(M²(c+2))
     − Σ_{common codim c} J_ij/M² ] h^(c+2)
 + O(h^(c+3)).
```
In particular a single-site cap census is sufficient for the leading term but is not in general sufficient even for the next term. The correction from coincident exposed faces is a true paired statistic.

## Proof

Below the first cutoff and sufficiently close to it, the loss from one factor is L_i=1{D_i≤h}log((M−D_i)/(M−h)). Its first two Taylor terms at the moving endpoint are (h−D_i)/M and (h²−D_i²)/(2M²). Averaging them gives respectively M⁻¹∫₀ʰ Pr(D_i≤s)ds and M⁻²∫₀ʰ s Pr(D_i≤s)ds; the remainder averages to O(h³ Pr(D_i≤h)). Substitute the single-cap polynomials from simplex triangulation to obtain the first three terms inside the bracket.

Expand 1−∏(1−L_i). Terms with three or more losses are O(h^(c+3)). In a pair term, the intersection is empty for small h if the exposed faces do not intersect. Otherwise use a triangulation by vertices and the common exposed face: on each simplex each barycentric coordinate at a vertex not common to both faces is O(h), since D_i+D_j is strictly positive there. Thus their intersection cap probability is O(h^e), where e is the codimension of the common face. Put those bounded barycentric coordinates equal to h times new variables. The scaled pair integral is then the integral of (1−D_i/h)_+(1−D_j/h)_+ against the leading simplex density. This proves existence of J_ij and an O(h) residual in that scaled integral (and strict positivity when the common codimension is c). Every other pair has e≥c+1, giving only O(h^(c+3)). The signs in the displayed coefficient follow from inclusion–exclusion.

For a pinned example with b active functions constantly equal to M, c=0, A_i=J_ij=1, B_i=0. The quadratic coefficient becomes [b−binom(b,2)·2]/(2M²), i.e. b(2−b)/(2M²). This follows also by expanding the product of b copied Dickman factors. The result concerns the leading density constant, not pointwise powerful parts.