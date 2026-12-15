# Beyond affine Ferrers caps: exact quadratic tails and a general fault bound

The [multiaffine Ferrers formula](https://github.com/eliottcassidy2000/math/blob/5e0c77c88288e6e5ac1979f668bc3ac76dd07e3c/research/project11-multiaffine-ferrers-weighted-site-distance.md) uses the highest primitive coefficient. At higher degree, ignoring the nonprimitive top coefficients is not justified: the lower coefficients may also be highly divisible on a particular read row. A divided-difference bank supplies a general bound, and an exact case survives for higher coefficients constant on the base axis.

Let F(x,y)=Σ_j P_j(x)y^j on S×T over a DVR, with degree caps deg P_j<d_j, where d_j is nonincreasing. All T distances have valuation a. Let H_x be the row precision, with positive product weights. Restrict the maximal y-degree to less than |T|. Write Δ_k(h) for the distance on S for primitive polynomials of degree <d_k at row precisions h_x. Let η_k be the total T weight minus its k largest sites. Product witnesses give the general upper bound min_k Δ_k(H−ka)η_k.

## General lower bound by a divided-read packing

Choose k the highest index with primitive P_k. For each named (k+1)-subset J of T take the order-k divided difference Q_J of F in y. Its x-degree is <d_k and it is primitive: the degree-k coefficient enters with weight one, and higher coefficients enter with integral complete homogeneous symmetric polynomials on J. Every denominator in its explicit divided-difference formula has valuation ka. So at every row where Q_J is visible at H_x−ka, some site in J has a visible read. This is a lower bound on the *same* physical bank.

Give subsets J nonnegative prices λ_J, with sum of prices through y at most w(y). Summing the resulting inequalities lower-bounds the physical support by Δ_k(H−ka)Σ λ_J. The maximum price Σλ_J is
```
τ_k = min_(0≤i≤k) (sum of the |T|−i smallest weights)/(k+1−i).
```
Indeed deleting i sites removes at most i incidences from each selected subset, giving the upper bounds. For sufficiency, let t be their minimum. Then Σ_y min(w(y),t)≥(k+1)t (check the set of weights exceeding t). Choose marginals below those caps summing to (k+1)t. After dividing by t they lie in the convex hull of the indicators of (k+1)-subsets: the polytope [0,1]^T with integer prescribed sum has no nonintegral vertex. This realizes the prices. Minimize over k to obtain a general lower bound. It is not claimed sharp in general; for equal weights its factor is |T|/(k+1), rather than |T|−k.

## Exact case with arbitrarily many higher-degree slots

Suppose all P_j for j≥2 are constant in x and H is common to all rows. Then the product upper bound is attained and exact for the true minimum, even with y-degree well above one. Translate every y site by the clump center, which preserves the nested degree bank and the base-constant condition, and write y=π^a z. Here the z sites are residue-distinct.

If any scaled coefficient of degree ≥2 is visible at H, take the highest such index j. It is a nonzero constant across all x rows, so every x row has a nonzero value polynomial of degree at most j after dividing by its minimum coefficient valuation and reducing. The field root bound gives at least η_j in each row. This is bounded below by the proposed overall minimum: j is allowed with d_j=1, and H>aj, so Δ_j(H−aj) is the entire base weight. If no such coefficient is visible but one is primitive before scaling, then some allowed j satisfies H≤aj and the proposed minimum is zero. Otherwise the entire high part is both invisible and nonprimitive; the exact affine split applies to P_0+yP_1. This proves the formula in all cases. The mechanism is constancy across rows, not pretending higher coefficients were absent.

For illustration, the exact formula was replayed by exhaustive polynomial search over Z/9 on 15 grids with three residue-distinct y sites: five base sets (up to seven nodes) and staircase lengths (3,2,1), (3,1,1), (4,1,1). This is a finite raw-value calculation and not a statement about the source's arithmetic gluing.
