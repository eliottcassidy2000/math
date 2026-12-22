# Exact height of the integral sharp Artin tower

In [the integral sharp tower](https://github.com/eliottcassidy2000/math/commit/074953e12af92c48919f491b8b41cc9956663a43), set w_i=1/a_i, γ=Σ w_i, X_i=x_i^{a_i}, G=∏x_i, L=(X_i)^n, C=(X_i−X_d:i<d). Give x_i weight w_i. Both C^n and J^n=G^n L are homogeneous in this rational grading. Over any field, the largest nonzero weight in A_n=R/(C^n+J^n) is exactly

    H=n−1+d+(n−1)γ.

In particular, when all a_i=a, the minimum-length construction simultaneously achieves the lowest possible maximal-ideal nilpotence index, namely a(n+d−1)+d(n−1)+1. There is no length/height tradeoff for equal exponents, at any rung. For unequal a_i the weighted statement is sharp among homogeneous probes for this grading; no claim about the least ordinary height among arbitrary unequal-weight probes is made.

Proof. In the notation z for the grading, put P(z)=∏_i Σ_{e=0}^{a_i−1} z^{e/a_i}. Splitting R over the X_i monomials and using Y_i=X_i−X_d gives

    Hilb(R/L) = P(z) Σ_{q=0}^{n−1} binom(q+d−1,d−1) z^q,
    Hilb(R/C^n) = P(z) [Σ_{q=0}^{n−1} binom(q+d−2,d−2) z^q]/(1−z).

These identities can be treated as ordinary rational functions after clearing the weight denominators. Multiplication by G^n is injective in R/C^n (each X_i is monic in X_d). The two exact sequences therefore give

    Hilb(A_n) = z^{nγ} Hilb(R/L) + (1−z^{nγ}) Hilb(R/C^n).

The first summand has top degree nγ+(d−γ)+n−1=H. The second has top degree nγ−1+(d−γ)+n−1=H−1 by comparing numerator and denominator degrees; it is a finite polynomial in a fractional power of z because it is the Hilbert series of R/(C^n,G^n). Every named socle direction is homogeneous of weight H, so no graded probe retaining even one can lower the maximum. If a_i=a, multiply weights by a to recover the ordinary grading. The named monomial of total degree aH survives in every marked probe, even one without a grading, so its maximal ideal power at degree aH cannot vanish. In the graded construction all larger powers vanish. This proves optimal ordinary height for equal exponents.

For example d=3,a=2,n=2 gives the already sharp length 104 and also the sharp nilpotence index 12. Here the preserved monomials have degree 11.

Archive roles: the Hadamard length-versus-height example separates the two costs; the Ferrers marked corner identifies the last graded cell of the retained core; the simplex-versus-polygonal axis work supplies the binomial staircase that measures the remaining strips. This is an exact local height bound in a compatible integral model, not a global shtuka height theorem.
