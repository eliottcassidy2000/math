# High-order planar boundary obstructions are Frobenius interpolation tests

**Status:** PROVED for formal boundary data on distinct concurrent lines with prescribed second component y and sufficiently high-order first-component perturbation. No claim for unrestricted boundary maps, polynomial extensions, or the planar Jacobian conjecture.

Let h be the product of r≥2 distinct lines over a field of characteristic p>0. Choose nonzero representatives v_i=(a_i,b_i) for their directions. Prescribe (x+u(x,y),y) mod h, with u in degrees n≥2r−2, and write u_n for its homogeneous components. The [three-line resonance](planar_keller_three_line_frobenius_resonance_weil_20261210.md) generalizes exactly as follows. Set N=n+1. If p does not divide N, that layer always extends. If N=pm, the necessary and sufficient test is the existence of a degree-m homogeneous binary form P with
```
P(a_i^p,b_i^p) = b_i u_n(a_i,b_i)     for each i.
```
The tests are independent by degree. Thus obstructions in this high-order range occur only in the finite set of degrees n=pm−1 with m≤r−2. The criterion is invariant under rescaling each representative because both sides have degree pm.

## Construct the closed form one layer at a time

Use (x,Y) as mixed coordinates as in the three-line note. Extension is equivalent to finding a closed form α=A dx+B dY with A=0, B=u on the marked arrangement, at sufficiently high order for the formal inverse. Its homogeneous layer of coefficient degree n has radial contraction R=xA+YB, with dR=Nα. In a resonant layer N=pm this forces R=P(x^p,Y^p). Conversely every such R has a closed form with that contraction: assign the monomial x^(pi)Y^(pj) to x^(pi−1)Y^(pj) dx if i>0, and otherwise to Y^(pj−1)dY. The derivative in the other variable is zero. Match the prescribed radial values using the stated interpolation test.

In a nonresonant layer choose an arbitrary degree-N form R matching the radial values b_i u_n(v_i), which is possible since N≥r−1. Then α₀=dR/N is closed and has contraction R. For the resonant layer take α₀ from the monomial construction instead.

In either case the difference between the desired coefficient pair and α₀ at v_i annihilates v_i. It is therefore a multiple of dh(v_i), which is nonzero since the lines are distinct. Correct those r scalars simultaneously by adding d(hQ), where Q has homogeneous degree N−r. On each line the correction is Q(v_i)dh(v_i), independently of derivatives of Q. Ordinary homogeneous interpolation supplies Q because N−r≥r−1: for each i multiply the linear equations of all other lines and pad the degree by a form nonzero at v_i to produce an evaluation basis. This proof works in any field admitting the r marked lines. Sum the homogeneous closed forms and apply the same mixed-coordinate inverse. No integration at a resonant degree is used.

## Exact arity and dimensions

Frobenius sends the r distinct directions to distinct directions. Evaluation of degree-m forms there has rank min(m+1,r). When a horizontal line is present, the radial data have zero in that coordinate and the criterion likewise requires zero there. Intersecting with this coordinate hyperplane lowers the ambient and interpolating dimensions by one, so the obstruction codimension is still r−min(m+1,r). The degree bound for u ensures its individual branch evaluations can be prescribed arbitrarily by homogeneous interpolation.

For r≥m+2, every subset of at most m+1 lines passes the test; testing all (m+2)-subsets detects the full obstruction. More economically, choose any m+1 base directions to determine P and add just one other direction at a time. Fewer lines per test cannot suffice, since every data vector passes on that many lines. For instance over F₇ at N=14 (m=2), take the four directions (t,1), t=0,1,2,3 and u=x(x−y)(x−2y)y^10. Every triple passes, but the four radial values 0,0,0,6 are not evaluations of one quadratic over F₇.

Here the arity is controlled by the Frobenius-compressed degree m, not the original jet degree N. The [first differing proper-subgroup marks](https://github.com/eliottcassidy2000/math/commit/42848434fcd50386cb7311f111eb4962e6765d7e) provide a parallel question about when small restrictions suffice; neither method implies a comparison with the other.
