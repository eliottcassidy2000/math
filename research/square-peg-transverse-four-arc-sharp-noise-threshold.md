# Square pegs: exact perturbation budget for four marked rough arcs

This supplies an existence certificate—not merely a small shape score—when the four marked arcs have a transverse affine model. [Thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797478113271209). The four arcs may be arbitrarily rough. No derivatives of the actual curve are used.

Fix the four corners P_A,P_B,P_C,P_D of a nonzero counterclockwise square; J is the positive quarter-turn. On four points define the linear defect
```
L(X) = (X_C−X_B−X_D+X_A, X_D−X_A−J(X_B−X_A)).
```
If X_A≠X_B, L(X)=0 iff X is a counterclockwise square in the designated order. Take four model segments P_i+t_i w_i, |t_i|≤1, and require the 4×4 matrix M (of t ↦ L((t_i w_i)_i)) to be invertible. Write four actual continuous arcs as X_i(t_i)=P_i+t_i w_i+e_i(t_i) with |e_i|≤ε_i. Write L_i for the restriction of L to the two coordinates of vertex i. Define a nonnegative row budget
```
b_j = Σ_i ε_i ||row_j(M⁻¹ L_i)||₂.
```
If max_j b_j≤1 there is a zero of L on the four arcs: the map t↦−M⁻¹L((e_i(t_i))_i) is continuous and maps the closed parameter cube to itself, so has a Brouwer fixed point. To ensure an actual square, demand that the A and B tubes are disjoint. The bound is exactly sharp for obtaining a zero uniformly from only these per-arc errors: if b_j>1, shift each arc by a constant vector of length ε_i in the direction attaining the j-th signed row maximum (arbitrary when its contribution is zero). Now the unique formal parameter solution has j-th coordinate −b_j, outside the cube. This sharpness concerns the four specified arcs and matching, not other points of a Jordan curve.

## Explicit threshold and exact arithmetic

Take w_A=w_B=w_C=(h,0), w_D=(0,h), h>0. Write L(X)=(E_x,E_y,Q_x,Q_y). The four rows of h M⁻¹ applied to this four-vector are
```
−Q_x,   −E_y−Q_x−Q_y,   E_x−E_y−Q_y,   −E_y.
```
On per-corner errors in the plane, those are respectively
```
A_x+A_y−B_y−D_x,
A_y+B_x−C_y−D_x,
C_x−C_y+B_y−D_x,
−A_y+B_y−C_y+D_y.
```
Thus for common error ε the four unscaled row norms are 2+√2, 4, 2+√2, 4. The exact threshold is ε=h/4, equality included. If the square has side s>0 and h≤s/8 then the four tubes are disjoint at the threshold, and the actual square's side is at least s−2(h+ε)≥11s/16. For the hostile control ε>h/4, choose it only slightly larger so all tubes remain disjoint; translations that maximize the second row leave no solution on these matched arcs.

More generally, rational endpoints make the four row budgets effective. One can use four componentwise boxes instead of four Euclidean discs, replacing each row norm by the support of that box (a sum of absolute rational terms). If three or four nearby grid samples certify an entire arc stays in a tube using a modulus of continuity, this works directly on the rough curve, without taking any mesh limit.

## What transports

- [Angular score and shared switch coloring](https://github.com/eliottcassidy2000/math/blob/77e85a3bd62cbe1c00122dd36747ad524cb7d032/research/square-peg-four-point-tournament-angular-certificate.md): angular comparison verifies shape; this fixed point converts local shape and independent directional motion into exact existence on the curve. Keeping a nonzero model supplies scale at the same time.
- [Euler's interior-center rotation witness](https://github.com/eliottcassidy2000/each-problem/blob/6633ecf03543899afca51aba44c23a00dc2a4dfb/square-peg/interior-center-rotation-and-tied-comparison-moments.md): central-reflection error can locate candidates with a positive radius, but existence from the present lemma also needs four compatible arc directions, not just Hausdorff proximity of four points.
- [Smoothing-cut compactness](https://github.com/eliottcassidy2000/math/commit/6084f3b0f7c77b1e89286fcffa84c32f995aa89d) and atlas cards A11/B02: preserve the whole marked joint map, and charge perturbations to its weakest row. Separate one-edge or pairwise margins do not make a four-dimensional map invertible.

Scope: this proves an open-in-the-uniform-topology sufficient condition around transverse models. It does not show that an arbitrary Jordan curve has a set of four arcs satisfying the budgets; permitting a named model with arbitrarily small h is not a solution to that existence step.
