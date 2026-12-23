# Four-layer Keller: twelve more rank-two chambers closed
Session 055, [pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000055-lpn-to-lwe/README.md) only, independent pure algebra. Numbering follows the exact [27-chart catalogue](https://github.com/eliottcassidy2000/math/commit/68e391308cc9e6b51f7f2872bdfef089e144deff).

**Result.** Charts 8,9,12,13,15,16,18,20,21,22,23,24,26 force shear. Chart 12 was already closed, so 12 new charts are eliminated. Chart 11 admits nonshears only possibly at a=1 and has explicit examples there. Fourteen charts remain in the necessary list, one restricted to a=1. This is not the general Jacobian conjecture.

## Two shear layers, exact local tests
For each of the 13 listed charts, two layers have isolated trace and self determinant; thus both are homogeneous shears. In the parallel case each remaining layer has an isolated cross with at least one of these two shear layers (check the catalogue), forcing the full map triangular in their common coordinates, hence shear. For independent directions conjugate to
S=(0,A x^(s+1)), T=(B y^(t+1),0), AB≠0.
Their cross is a nonzero mixed monomial proportional to x^s y^t. A field V whose cross with S vanishes has V1 depending only on x, and whose cross with T vanishes has V2 depending only on y. If both vanish and V has isolated trace, V=0, which is forbidden. If just one vanishes and V has isolated trace, its determinant is a pure one-variable monomial or zero: e.g. V1=f(x), div V=0 implies V2=−f'(x)y+g(x), det DV=−f'(x)^2.

These tests close charts 8,15,16,18,21,22,23,24: respective two isolated shears and a third trace-isolated field with both crosses zero are
8 (b,d;a), 15 (a,d;b), 16 (a,d;b), 18 (b,c;a), 21 (a,b;c), 22 (a,b;c), 23 (a,c;b), 24 (a,c;b).
Charts 13,20,26 have respectively (a,d;b), (a,c;b), (a,c;b), where b is trace-isolated and has an isolated cross with at least one of the two shears. The mixed cross of the independent shears equals the degree of det Db and no other expression. The mixed monomial cannot cancel the pure one-variable determinant.
Chart 12 uses the catalogue argument: both crosses of C with the two shears vanish, so div C is pure powers and cannot cancel their mixed cross.

## Chain chart 9, and the exact residual of chart 11
Chart 9 has c=a+b,d=a+c=2a+b, and bd=cc. Write A=(0,A0 x^(a+1)), B=(B0 y^(b+1),0). Both shear coefficients nonzero. Let alpha=A0(a+1), beta=B0(b+1), Q=alpha beta.
The equations div C+C(A,B)=0 and C(B,C)=0 give
C2=U y^(c+1), C1=Q/(a+1) x^(a+1)y^b−U(c+1)x y^c+V y^(c+1).
Also C(A,D)=0 implies D1 depends only on x. The equation C(B,D)+det DC=0 gives
D2_x=[(Q x^a y^b−C2_y)C2_y]/(beta y^b).
Thus D2 is a sum of monomials proportional to x^(a+1)y^c, x y^(2c−b), y^(d+1). Now div D+C(A,C)=0 requires div D=alpha x^a C1_y. On the right the monomial x^(2a+1)y^(b−1) has nonzero coefficient alpha Q b/(a+1). On the left the only possible x exponents are a+1,1,0,d. Since b>a≥1, 2a+1 is different from every one and b−1>0. Contradiction.

Chart 11 has c=a+b,d=b+c,ad=cc. Swapping the roles of a,b and the coordinate axes reduces exactly to the preceding chain argument, except that the nonrepeated shift is now a rather than b. For a>1 the same monomial obstruction holds. At a=1 the monomial becomes pure x^d and can cancel. In fact for any b≥3 the explicit composition
F=(x+v y^(b+1), y+u(x+v y^(b+1))²), uv≠0,
has exactly four nonlinear homogeneous layers of shifts 1,b,b+1,2b+1, all equalities of chart 11 and no others. It is nonshear (its two independent nonlinear coordinates cannot have a one-dimensional common image) but invertible. Thus the exceptional boundary is real, not just a failure of this proof. Classification of a=1 within this chart remains open.

## Archive bridge
The "two clean reads" test is a named two-shore obstruction, analogous to the recent Andrica unbalanced-shore nullity result, but this proof uses polynomial monomial supports rather than prime approximation. Roots: [three-layer classification](https://github.com/eliottcassidy2000/math/commit/ac432f6bfa73bacc8583cc4cb3436d54f0877a03), [two-layer sparse Keller](https://github.com/eliottcassidy2000/math/blob/main/research/planar_keller_two_nonlinear_degree_layers_are_shears_20261214.md), [radial interpolation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/planar_keller_frobenius_radial_interpolation_weil_20261210.md).
