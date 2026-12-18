# Fixed-budget speed allocation with hard floors and caps

The [linear Poisson allocation](https://github.com/eliottcassidy2000/math/blob/7951169b943b8fc57ba3f3306a02aa8fb70910a9/research/tournament-fixed-gap-common-bias-optimal-bond-budget.md) allows every positive bond speed. Here impose positive floors L_j and caps U_j as well as Σs_j=S, with ΣL_j≤S≤ΣU_j. The exact optimizer is unique for any such feasible budget. If the positive ground vector of diag(s)A is x, optimality is equivalent to a **clipped** allocation

    s_j = min(U_j, max(L_j, c x_j))

for some c>0. The vector x is normalized arbitrarily, with c adjusted accordingly. Global clipping of the original unconstrained Poisson vector is not asserted: the ground vector must be computed with the named saturated bonds.

## A strictly convex comparison and proof

Let A be the common-bias Dirichlet matrix, diagonal r+l and off-diagonal −sqrt(rl). The reciprocal gap is the largest eigenvalue of A^(−1/2) diag(1/s) A^(−1/2), equivalently

    μ(s)=max_(xᵀAx=1) Σ_j x_j²/s_j.

It is strictly convex on the positive speed orthant. Indeed for distinct speed vectors s,t choose an optimizer at their interior convex combination; it has all entries nonzero by the irreducible positive ground state. Applying strict convexity of 1/u at any differing coordinate yields the strict inequality before even taking the maxima at the endpoints. The ground eigenvalue is simple, so μ has derivative −x_j²/s_j² at the displayed normalization (differentiate the Rayleigh formula with its unique eigenray). The feasible set is compact; strict convexity gives a unique optimum. The first-order conditions equate x_j²/s_j² at free speeds, put it no larger than that common value at floors, and no smaller at caps. These are exactly the stated clipping rule and suffice by convexity. If every speed is fixed at a bound, the same threshold can be chosen between the two marginal groups; the extreme total budgets fix all coordinates directly.

One can recast the ground equation as a capped Poisson condition. Rescale x so the clipping constant is 1 and let λ be the optimum. Then

    A x = λ x / clip(x,L,U),       Σ clip(x,L,U)=S.

On a free bond the right side is the constant λ, so each free segment is an ordinary Poisson problem with boundary values from the saturated bonds. On a capped or floored bond the right side instead stays proportional to x. This makes the distinction from simply clipping an unconstrained solution explicit.

## Four-bond calculation

Take m=5, r=l=1 and S=4. The unconstrained profile (0.8,1.2,1.2,0.8) is not feasible with floors 0.75 on the two ends, caps 1.05 on the two middle bonds, caps 2 on the ends, and floors 0.5 on the middle bonds. The optimizer is (0.95,1.05,1.05,0.95). To check it, reflection makes the ground vector x=(a,b,b,a); set t=b/a. Its equations are λ=0.95(2−t)=1.05(1−1/t). The positive solution has t>1.05/0.95, as the first expression is larger at that ratio and decreases while the second increases. Thus b/1.05>a/0.95, precisely the clipping inequality for the two cap bonds; the two end speeds are free. This gives the exact profile without a numerical eigensolve.

The result concerns local clock design, not the feasibility of physical moves involving other Steiner clocks.
