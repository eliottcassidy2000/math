# The exact five-point balanced frame potential: triangular bipyramid is forced

Cycle 127/223 · 000112 (manifest only; independent finite geometry). This closes the strict five-point floor in 111, rather than just detecting failure of the spherical 2-design. For any five unit vectors n_i in R³ with Σ n_i=0,
   Σ_{i,j}(n_i·n_j)² ≥ 17/2,
with equality exactly a triangular bipyramid (antipodal pair perpendicular to the equilateral triple), up to rigid motion and labeling.
Consequently for the rank-two Frobenius exterior estimator on the equal-diagonal face, the exact d=5 degree-two excess is |β|⁴·9/1250. Indeed 2/5⁴·(17/2−25/4)=9/1250. This is the precise 3+2 rather than 4+1 five-point extremizer, not a Pollock or Moore theorem.

## A sharper rank-null inequality
Let X be real 5×5 Gram, diag1, X1=0, rank≤3. Pick unit z⊥1 in ker X. Define X0=(5/3)(I−J/5−zzᵀ), and E=X−X0, so E1=Ez=0, trace E=0, tr X²=25/3+||E||_F². Diagonal E_ii=δ_i=(5z_i²−1)/3. For row i the four off-diagonal entries have sum −δ_i and inner product with the remaining z_j equal −δ_i z_i. The Gram of the two coefficient vectors is [[4,−z_i],[−z_i,1−z_i²]], determinant 4−5z_i². This determinant is positive: z_i²≤4/5 from z⊥1, and equality would make the rank-three benchmark projection have zero ith diagonal, hence X_ii=0 (X acts on the same supporting subspace), contradiction.

The least Euclidean squared norm satisfying those two row constraints is δ_i²(1+5z_i²)/(4−5z_i²), by inverting the 2×2 Gram. Including the diagonal and summing over i gives
 tr X² ≥ 25/3 + Σ_i 5δ_i²/(4−5z_i²)
        =5Σ_i 1/(4−5z_i²),
using Σ z_i²=1. Therefore all that remains is a scalar but truly constrained five-label inequality.

## Scalar inequality with exact extremizers
For real z_i summing to zero and Σ z_i²=1,
  Σ_i 1/(4−5z_i²) ≥ 17/10,
with equality iff, up to sign and permutation, two entries are −√(3/10) and three are √(2/15).
At a boundary |z_i|=√(4/5) interpret the left side as +∞; a minimizer exists in the interior by compactness. Write f(z)=1/(4−5z²). Lagrange multipliers apply since the two constraint gradients are independent, and every coordinate solves
 f'(z)−2λz=μ.
Its derivative f''(z)−2λ is even and strictly increasing with |z| (f''=10/(4−5z²)^2+200z²/(4−5z²)^3). Hence the equation has at most three distinct roots. If there are three, the middle root has strictly negative derivative and cannot occur twice at a local minimum: the vector which changes one equal middle coordinate by +1 and another by −1 is tangent to both constraints and has negative constrained Hessian. Thus the middle root has multiplicity one.

If there are two distinct roots, multiplicities are 1+4 (singular boundary) or 2+3 (the claimed extremizer, objective 17/10). One root cannot satisfy the constraints. For three distinct roots a<b<c0, after possible overall sign flip the multiplicities are (2,1,2) or (1,1,3). Both reduce to exact factorizations:

- (2,1,2). Let y=b²≥0. Then a²+c0²=(1−y)/2, ac0=(3y−2)/8. The middle condition gives y≤2/15. Summing reciprocals yields g(y)=64(11+5y)/(484+340y+225y²)+1/(4−5y). Directly
 g(y)−17/10 = (15y−2)²(85y+22)/[10(4−5y)(484+340y+225y²)] ≥0,
with equality only at y=2/15, where roots merge.

- (1,1,3). Let y=c0². Constraints yield a+b=−3c0, a²+b²=1−3y, ab=6y−1/2. Since b≤c0 and the two roots are real, 1/20≤y≤2/15. Put D=(30y−3/2)², which is positive away from the singular lower endpoint. The objective is g(y)=(3+15y)/D+3/(4−5y). Directly
 g(y)−17/10 = (2−15y)(−5100y²+2160y+69/4)/[10D(4−5y)] ≥0.
The quadratic is positive throughout the interval (for example −5100y²≥−5100(2/15)² and 2160y≥108). Equality only at y=2/15, where a=b.

These rational factorizations prove the scalar minimum and classification. Independent numerical projected-gradient checks from 100 random starts agreed with minimum 1.7000000000000013, but the proof above is analytic.

## Recovering geometry
At equality the null vector z has two constant negative labels and three positive labels. The relations X1=0 and Xz=0 imply the physical vector sums in each group separately vanish. Thus two form an antipodal pair ±u and three form an equilateral triple in a plane E. Their covariance is 2uuᵀ+(3/2)Proj_E, so tr X²=17/2+6||Proj_E u||². Equality forces u⊥E, and the configuration indeed attains 17/2. This proves uniqueness.

## Arithmetic bridge
Combining with 111 proves exact d=5 excess on the first-order-optimal basis face, with a concrete 3+2 geometry that replaces the regular tetrahedron at d=4. Off-face tradeoffs between first and second degree still need optimization. Three roots: [five recurrence QR geometry](https://github.com/eliottcassidy2000/math/commit/9f3008df332a84492d2b1a50150f3dfec93bc082), [five clocks](https://github.com/eliottcassidy2000/math/commit/6ae8ea836d6353b56c7d948d74bb41c03f992f71), [covering-min frame potential](https://github.com/eliottcassidy2000/math/commit/0fd5195736d60298954da9f59903db7224f3e9dd). The underlying exact transition is 4-point tight tetrahedron → five-point unbalanced-frame triangular bipyramid → six-point tight octahedron; it supplies a specific proof model for the user's 3→5 split rather than a numerical analogy.
