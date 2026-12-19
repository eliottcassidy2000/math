# A five-adic obstruction to every rational affine pinned cube formula

Let F(x)=(x³−x)/6. There do not exist four rational affine functions x_1(m),…,x_4(m) for which, on an infinite set of integers m,

    x_1+x_2+x_3+x_4 = 4m,
    F(x_1)+F(x_2)+F(x_3)+F(x_4)+F(m) = m³.

In fact there is no such affine chart over Q_5. This allows rational coefficients of any height and does not assume positivity, integrality or distinctness. It separates the pinned positive Pell families from the flexible affine atlas on structural grounds.

## Forced zero at the extrapolated origin

By polynomial identity, the four deviations from m have sum zero at all m, and their FCC coordinates X,Y,Z are affine. The tetrahedral identity gives

    m(X²+Y²+Z²) + XYZ = m(m²+5)/3.

At m=0 at least one of the coordinate intercepts vanishes. Relabel so that Z=cm. Write (X,Y)=v m+w with v,w in Q_5². Divide the identity by m and compare coefficients using Q_c(x,y)=x²+y²+cxy:

    Q_c(v)=R=(1−3c²)/3,
    B_c(v,w)=0,
    Q_c(w)=S=5/3.

Here B_c is the symmetric bilinear form associated to Q_c. The number R is never zero in Q_5, since 1/3 is not a square modulo 5. Nonzero norms and orthogonality make v,w independent. Hence with D=1−c²/4,

    R S = D det(v,w)².

This identity is the marked two-axis determinant test; the scalar conic on c alone is not sufficient.

## Local contradiction

- If v_5(c)<0, then v_5(R)=v_5(D)=2v_5(c). The two sides of the determinant identity have opposite valuation parity because v_5(S)=1.
- Otherwise R is a unit (3c² cannot be 1 modulo 5), so the identity requires v_5(D) odd. In particular c≡±2 mod 5, giving R≡3 mod 5.
- But Q_c(x,y)=(x+cy/2)²+D y². With v_5(D) odd, the two terms have opposite valuation parity whenever both are nonzero. If their sum is a unit, the first term has valuation zero and the second has strictly positive valuation. The unit is therefore a square modulo 5, contradicting R≡3.

Thus even the enlarged Q_5 affine model is empty. This is not a local obstruction to a point of the pinned chart at a specified m: it rules out a linear section across m. In particular the earlier [pinned Pell families](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md) remain valid and the unpinned/non-centered [affine atlas](https://github.com/eliottcassidy2000/math/blob/4d4a5676bce91f2ad2f778018adf1b2edab4bad9/research/pollock-affine-cube-atlas-98-percent-and-four-term-rung.md) is unaffected. The [antipodal rigidity theorem](./hadamard-pollock-centered-prime-cube-symmetry-rigidity.md) uses prime roots at actual points; the obstruction here uses one auxiliary place on the entire family and applies on composite progressions as well.

A check on the missing determinant information: c=4/7 passes the determinant square-class test, since (1−3c²)/(5(4−c²))=1/900. But the determinant test cannot manufacture the two norm vectors: already Q_c(v) cannot have the unit residue 3 at 5.
