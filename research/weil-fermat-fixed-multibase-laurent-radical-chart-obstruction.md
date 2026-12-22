# Fixed multibase Laurent/radical charts cannot produce the second Fermat orientation infinitely often

2026-12-22. Extend the [bounded rational norm-chart obstruction](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/weil-fermat-bounded-rational-orientation-chart-obstruction.md) from rational coefficients and power-of-two root scales to arbitrary fixed radical denominators, algebraic coefficients, and any finite list of rational exponential bases in a Laurent chart. This constrains proposed constructions of second primitive sum-of-squares orientations. It does not prove that the Fermat numbers beyond the first five are composite.

## Theorem

Set M_n=2^(2^(n-1)), F_n=M_n²+1. Fix positive rational bases u_1,...,u_s, a positive integer D, and fixed Laurent polynomials A,B with algebraic number coefficients. At n evaluate them at

    X_i = u_i^(2^(n-1)/D)   (positive real radicals).

If the values are integers with A(X)²+B(X)²=F_n for infinitely many n, then all but finitely many such orientations are canonical up to signed coordinate swaps. More precisely the evaluation splits into finitely many marked radical-phase lanes; each lane either has finitely many integral norm hits, or its norm identity is forced and it is a fixed rational Gaussian rotation of the canonical orientation. Such a noncanonical identity lane gives at most one integral norm hit.

The same conclusion holds for two fixed rational functions, rather than Laurent polynomials, of a *single* radical scale M_n^(1/D), with coefficients in any fixed number field. It also covers rational functions of finitely many powers of this same scale by combining their denominators. No general multivariate rational-function (non-Laurent denominator) theorem is asserted.

## 1. Mark the actual radical phase before rationality descent

Write D=2^k d with d odd, and for n>=k+1 put v=2^(n-1-k). On fixing the residue r=v mod d we have v=dT+r and

    u_i^(2^(n-1)/D) = u_i^(r/d) u_i^T,
    M_n = 2^(2^k r) (2^T)^D.

If d>1 then gcd(r,d)=1; if d=1 put r=0. There are finitely many r, each with unbounded T if it occurs infinitely often. For positive rational bases, the factors u_i^(r/d) are fixed algebraic numbers on this lane. Introduce one variable Y_p for each prime p occurring in a numerator or denominator of any u_i, also include p=2. Express u_i^T as the corresponding Laurent monomial in Y_p=p^T. Combining coincident monomials gives fixed Laurent polynomials A_r(Y),B_r(Y) over a finite algebraic coefficient field.

A nonzero Laurent polynomial L in these independent prime variables cannot vanish at Y_p=p^T for arbitrarily large T. Indeed L(p^T)=sum_m c_m b_m^T where b_m=prod p^(m_p) are distinct positive rational numbers by unique factorization. Divide by the largest b_m^T; its nonzero coefficient survives while all other terms tend to zero. This works for complex algebraic coefficients as well.

Choose a finite normal coefficient field containing all A_r,B_r coefficients. If A_r(p^T) is a rational integer infinitely often on the lane, its value agrees with every Galois-conjugate polynomial at those T. The dominance lemma forces equality as Laurent polynomials. Hence A_r has rational coefficients; similarly B_r. The norm discrepancy

    A_r²+B_r² - (2^(2^(k+1)r) Y_2^(2D)+1)

also vanishes identically if it vanishes infinitely often on that lane.

## 2. The odd radical component is irreducible, not an extra norm factor

Put c=2^(2^k r). The factors c Z^D±i are irreducible over Q(i). Indeed for a root alpha, eta=2^r alpha^d is a primitive 2^(k+2)-th root of unity, since eta^(2^k)=±i. It generates the degree-2^k cyclotomic extension K=Q(eta) over Q(i).

If d>1, take a normalized valuation above 2 on K. It has v(2)=2^(k+1) and v(eta)=0 (the standard total ramification of 2 in the 2-power cyclotomic field). The equation alpha^d=2^(-r) eta gives a root valuation -r 2^(k+1)/d of reduced denominator d, since gcd(r,d)=1. Thus any extension of K containing alpha has ramification degree divisible by d, so [K(alpha):K]>=d; equality holds by its degree-d polynomial. Therefore [Q(i,alpha):Q(i)]=2^k d=D. For d=1, the pure cyclotomic calculation alone suffices. This also proves irreducibility without assuming the radical appears in a rational chart.

These two irreducibles remain prime in the larger Laurent ring Q(i)[Y_p^±1], since adjoining variables and inverting monomials preserves their prime ideals; neither is divisible by a variable. In

    (A_r+i B_r)(A_r-i B_r)=(c Y_2^D+i)(c Y_2^D-i)

conjugation swaps the two primes, so each factor must consist of one of them times a Laurent-ring unit. Such a unit is C prod Y_p^m_p. The product of the unit and its conjugate is 1, forcing every m_p=0 and C conjugate(C)=1. Thus

    A_r+iB_r=C(cY_2^D±i), C∈Q(i), |C|=1.

This is exactly a single rational Gaussian rotation, even though the original chart had many exponential scales.

Write C=(u+iv)/w in primitive integer form u²+v²=w². As in the rational-chart obstruction, if w>1 integrality of both evaluated coordinates forces w|M_n²+1; to see this, u and v are units mod w and one linear congruence combined with u²+v²=w² gives M_n²=-1 mod w. Distinct Fermat numbers are pairwise coprime. Therefore w>1 works on at most one n per marked identity lane. For w=1 the rotation is a signed coordinate swap. Every lane with a nonidentically vanishing conjugation or norm discrepancy has only finitely many hits by the dominance lemma. Taking finitely many lanes proves the theorem.

## 3. Single radical rational functions

Instead take fixed rational functions of S=M_n^(1/D) over an algebraic number field. On one lane S=2^(r/d)Y with Y=2^T. If either evaluated coordinate is rational at infinitely many T, its conjugate rational-function differences have infinitely many roots and hence vanish identically. Thus the lane functions are rational over Q. A nonconstant denominator in reduced coprime integer representation cannot give integer values at infinitely many unbounded integers Y: its value must divide the fixed nonzero resultant with its numerator, and its magnitude tends to infinity. Therefore both coordinates are polynomials on any infinite lane. Apply the polynomial norm argument in Sections 1–2. There is no claim of effective uniform bounds for all number fields and coefficient heights here.

**Boundary.** A noncanonical chart may still work on finitely many specific rungs; the known orientation at F_5 is compatible with that. Constructions with genuinely n-dependent coefficients, degrees, radical denominators or bases are not excluded. More general multivariate rational charts may hide integrality along a sparse exponential sequence; we have not shown that their denominators are Laurent units. A proof of exactly five Fermat primes would need an actual second orientation (or another compositeness certificate), not this obstruction alone.

## Fresh archive transfers

* [THM-3142 prime-power-predecessor Newton separation](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/01-canon/theorems/THM-3142-prime-power-predecessor-newton-separation-and-composite-window-census.md) uses the primitive slope denominator to force a full local degree. Here the odd part d survives the 2-power cyclotomic base extension and cannot split off a new orientation.
* [October reciprocal Lucas carrier reconstruction](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/05-knowledge/results/reciprocal_lucas_carriers_20261028/THEORY.md) distinguishes independent conjugate choices from one consistent global inversion. Here each conjugate of a fixed coefficient chart must agree along the same physical phase, rather than being chosen separately at each n.
* [Golden Legendre elliptic ports](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/05-knowledge/results/golden_legendre_ports_20261016c.md) shows why a common scalar invariant (j=2048) does not identify marked extension data. Our norm equality alone does not identify the two Gaussian factors across radical phases; irreducibility over the fixed coefficient field and the named phase are the actual constraints.

No global Fermat compositeness, planar Jacobian, or absolute-shtuka conclusion is claimed.
