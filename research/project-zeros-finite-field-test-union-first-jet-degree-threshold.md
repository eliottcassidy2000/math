# Finite-field gluing tests and the exact degree at which a first derivative can hide

The [13-vertex seam](https://github.com/eliottcassidy2000/math/blob/89e5bf5cda44ca5e08faaf8d2ae08a639b70872f/research/project-zeros-frobenius-compatible-set-repair-not-infinitesimal.md) has one Frobenius-compatible set section over all finite fields, but no natural section on first-order algebras. Here is a quantitative statement for polynomial approximations to that set section.

Let S be a finite nonempty set of test degrees. In the algebraic closure of F_p put U=union over d in S of F_(p^d), and let u=|U|. Let V→Q be a quotient of finite-dimensional F_p-representations with kernel the fixed line F_p J. Suppose the linear sequence does not split G-equivariantly. If an F_p-polynomial map F:Q→V restricts to an equivariant section on each test field, then

    total degree(F) >= u.

The right-inverse equality is only required at the tested points; it need not initially be a polynomial identity. No mixed-coordinate test across different fields is assumed.

## Proof

For x∈Q(F_p), the univariate defects in t are

    πF(tx) − tx,     F(tgx) − gF(tx).

Each vanishes at every t in U: both tx and tgx belong to the same tested field as t. If the total degree were <u, both defects would vanish as polynomials, since a nonzero univariate polynomial cannot have that many distinct roots. Taking their coefficients of t gives πD(x)=x and D(gx)=gD(x), where D is the genuine F_p-linear first derivative of F at the origin. This splits the linear sequence, a contradiction.

**The invisibility bound for first derivatives is sharp.** Form the monic polynomial P_U(T)=∏_(a∈U)(T−a) in F_p[T]. Its coefficients are in F_p because U is Frobenius-stable. Its derivative at zero is nonzero because zero is a simple root. In any dimension, the polynomials

    P_U(x_i) / P_U'(0)

are zero on all tests and have the i-th coordinate linear form as derivative. At degree u, any derivative can therefore be suppressed or installed without altering a single tested value. This proves sharpness for the jet detector, **not** that an actual equivariant section polynomial always exists at that lower degree.

There is also an explicit finite upper bound when a compatible Frobenius-equivariant set section exists on the tested fields. Choose a linear section s₀ of π and encode the difference along J by a scalar function on the union of the tested Q-points. Extend that scalar function by zero to the rectangular grid U^dim(Q). The extension is Frobenius-equivariant. Tensor-product Lagrange interpolation has separate degree at most u−1; uniqueness on the rectangular grid makes its coefficients Frobenius-fixed. Add its multiple of J to s₀. This gives an actual formal right inverse that is G-equivariant on the tested points, of total degree at most dim(Q)(u−1) (or 1 if larger). The extension by zero is not claimed G-equivariant on artificial mixed-coordinate points.

## Numbers

For the first four field degrees at p=3, the union reduces to F_81 ∪ F_27, whose intersection is F_3; the sharp jet threshold is 105, not 81. Through degree five the threshold is 345, and through degree six it is 1041. Inclusion–exclusion computes the exact union size, since an intersection indexed by degrees d_i is F_(p^gcd(d_i)). These cutoffs apply directly to the 13-vertex seam. They distinguish how many finite field realizations were tested from whether the marked first-order transport was tested. They are not a reconstruction of the arithmetic Frobenius.
