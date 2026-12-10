# Formal Weyl shears: the center test and the full lifting ladder

December 10, 2026. A controlled bridge between the seminar's [formal planar boundary resonances](https://github.com/eliottcassidy2000/math/commit/4a314e230fb39511ffdbeea3a00ae959b2c655e3) and its marked Frobenius-gluing theme. This is a formal gradient-shear theorem, not a polynomial Jacobian or Dixmier result. The starting power formula is [Bavula's first-Weyl-algebra identity](https://arxiv.org/abs/0708.1620); the point here is what changes upon completion, what cancels at the center, and what the integral lift actually requires.

## All formal center translations arise; some do not lift one digit

Work over k=F_p in the Weyl algebra with formal series coefficients in y=(y_1,…,y_n) and polynomial dependence on the operators ∂_i, with [∂_i,y_j]=δ_ij. The center is k[[Y_1,…,Y_n]][X_1,…,X_n] with Y_i=y_i^p and X_i=∂_i^p. The coefficient algebra is complete in the y variables. A shear ∂_i↦∂_i+f_i(y) fixing y exists exactly when the formal form f=Σ_i f_i dy_i is closed.

On the center the shear is X_i↦X_i+G_i(Y), where

    G_i(Y) = f_i(y)^p + ∂_i^(p−1) f_i(y), read in Y.

The identity is one-variable with the other y-coordinates held constant; it passes to formal series coefficientwise, since each fixed jet on the right or left uses only finitely many coefficients. Center identification itself follows by commuting separately with all y_i, then all ∂_i in the ordered Weyl basis.

Every formal translation G occurs, even if Σ_i G_i dY_i is not closed. Choose f_i=y_i^(p−1)b_i(Y), which is automatically closed as a form in y. Put Φ_i(b)=Y_i^(p−1)b^p. Then G_i=Φ_i(b_i)−b_i, solved by

    b_i = − Σ_(j≥0) Φ_i^j(G_i).

The series converges in the maximal-ideal topology, since Φ_i raises every monomial degree by an increasing amount. This constructs a specific additive section of the center map.

For a prescribed characteristic-p shear f, a flat shear lift to Z/p² exists **if and only if the observed center form Σ G_i dY_i is closed**. In particular for n≥2, G_1=Y_2 and G_2=0 is seen on the mod-p center but does not lift one more digit. Each scalar output or single coordinate alone misses the mixed obstruction.

## Why the mixed comparison reads the first obstruction

The coefficientwise formal de Rham decomposition of a closed form in characteristic p is

    f = dh + Σ_i y_i^(p−1) b_i(Y) dy_i.

For an elementary proof, index each coefficient of dy_i by the multi-index α of the monomial y^(α−e_i). In weight α the differential is exterior multiplication by the vector (α_i), with directions absent wherever α_i=0. If any α_j is nonzero modulo p, contraction on that direction proves exactness. Otherwise every available component survives, precisely as the displayed terms. Thus b is unambiguous and ∂_i^(p−1)f_i=−b_i(Y) (the exact derivative term contributes zero). Over F_p the p-th power term has the same coefficient series as f_i, with y replaced by Y, so its center form is closed. Hence dG=−db.

Lift the exact term using d of a lifted h. For a coefficient lift of the remaining terms, the mixed commutator divided by p and reduced mod p is

    y_i^(p−1) y_j^(p−1) · (∂b_i/∂Y_j − ∂b_j/∂Y_i)(Y).

Changing the lift by p times any form changes that divided defect only by an exact two-form. The displayed expression lies in the surviving multidegrees, all indices divisible by p, so it is exact only if it is zero. If it is zero, simply lifting the b-coefficients already produces a closed form mod p². This proves the claimed equivalence.

## Every later lift, coefficient by coefficient

For nonzero α let c(α) be the vector of its available coefficients in f, and put v(α)=min_{α_i>0} v_p(α_i). For any r≥1 the prescribed mod-p shear has a closed lift to Z/p^r **if and only if** for every weight α with v(α)<r, the vector c(α) is proportional over F_p to α/p^v(α) in its available directions.

Indeed the closedness equations at that weight are α_i a_j−α_j a_i=0 mod p^r. If v≥r there is no constraint. Otherwise cancel p^v and use a unit coordinate of the primitive vector: reduction forces proportionality. Conversely choose the lifted coefficients as an actual scalar multiple of that primitive integer vector. Different weights do not interact, so these choices give one compatible p-adic lift whenever all weights pass.

Consequently the *first* obstruction to the next integral level can occur arbitrarily late. For any j≥1, take α=(p^j,p^j) and f_1=y_1^(p^j−1)y_2^(p^j), f_2=0. It is closed mod p, lifts through mod p^j, and has no lift to mod p^(j+1). For j≥2 the observed mod-p center form is closed, so the first center test alone does not settle indefinite lifting. A compact register for the full lift problem keeps the primitive multidegree direction and the depth v_p(gcd α_i).

## The center-blind formal subgroup is inner

If G=0, write D_i=∂_i+f_i acting on the coefficient ring; all D_i commute and D_i^p=0 there. The operators

    P_i = Σ_(j=0)^(p−1) (−y_i)^j D_i^j / j!

satisfy D_i P_i=0 by telescoping, and P_i commutes with D_j for j≠i. Thus u=P_1⋯P_n(1) is a simultaneous horizontal solution with constant term 1. Conjugation by the unit u sends ∂_i to ∂_i−(∂_i u)/u=∂_i+f_i. The other direction is immediate because inner automorphisms fix the center. Unlike the polynomial one-variable readout, formal completion really permits nonzero center-blind shears, but within this subgroup they have an exact gauge interpretation.

## Exact across the center: one whole digit, not just a first test

The inner-kernel result rules out a tempting counterexample: two shears with the same center translation **cannot** have different lift depths. Their quotient is conjugation by a unit u(y), and a lift of that unit conjugates at every modulus p^r. Thus liftability depends only on G, and can be tested on the explicit section above.

In fact, for every r≥2:

    The shear f lifts closed modulo p^r
    ⇔ the center form Σ_i G_i dY_i lifts closed modulo p^(r−1).

To see this, write G(α) and b(α) for one-form coefficient vectors by multidegree as before. On these vectors the operator Φ=(Φ_i) shifts weight α to pα, with unchanged coefficients over F_p. Hence b(α)=−G(α)+b(α/p), where the second term is zero if α is not divisible by p. The section f lifts the weight α of b to weight pα; its allowable direction α/p^v is unchanged but its divisibility depth grows by one. The shear therefore lifts mod p^r iff b(α) lies in that line for every α of depth v<r−1. Along each chain α_0,pα_0,… the line is constant, so the triangular recursion makes this equivalent to the same conditions on G(α). Apply the full weight test to G at modulus p^(r−1).

The original next target can now be stated more sharply: do arbitrary determinant-one formal branch extensions admit a comparable complete shift by one digit under an appropriate center map, or is the equivalence particular to the gradient-shear subgroup? A useful control is to compare the above explicit later-failure families against the planar mixed-coordinate extension on two crossed branches.
