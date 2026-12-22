# Universal period-grade density and adjacent-grade binomial rigidity for Keller leading forms

22 Dec 2026, Weil. Extends [Neményi's Kummer-grade image](https://github.com/eliottcassidy2000/math/blob/830bcf001427e7bde80370743ff5a13312b6ed8e/research/nemenyi-keller-arbitrary-amplitude-kummer-grade-image-nonpure-binomial.md), [Heraclitus's unique quadratic-grade carrier](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-keller-quadratic-period-grade-unique-double-degree-window.md), and [the monic quartic three-tail method](https://github.com/eliottcassidy2000/math/blob/f7677255b7c345303c39320792415c217e60e644/research/weil-keller-monic-quartic-three-tail-square-top-collision-law.md).

Over C let R(w) be monic of degree n>=2, and define the admissible grade set I(R) of integers j>=1 for which a polynomial F_j of degree j satisfies R F_j'−(j/n)R'F_j=1. These are necessary period/leading-form grades of various planar Jacobian image models, not a classification of all polynomial maps.

**Theorem A.** If j_1<...<j_l are any distinct members of I(R), then j_l>=n(l−1)+1. In particular up to J there are at most floor((J−1)/n)+1 admissible grades, and their upper asymptotic density is <=1/n. This is sharp: R=w^n+c, c≠0 has all j≡1 mod n; the nonpure family R=w^n+βw, β≠0 has I=(n−1)k, n∤k by Neményi's exact chain law, also of density 1/n.

**Theorem B.** If I(R) contains j and j+n, then R is a shifted binomial (w-a)^n+c, c≠0. Conversely every shifted binomial has precisely I={j≡1 mod n}. Thus for any other shape, each phase modulo n has no two adjacent occupied levels, although overall density can still be 1/n.

## 1. Root-jet Vandermonde cancellation

If an admissible grade exists, R is squarefree: a repeated root makes the defining Wronskian zero there. No grade can be a positive multiple of n. For if j/n is integral, the highest term of F is a scalar leading multiple of R^(j/n); subtract that homogeneous solution. Any nonzero remaining lower degree s<j gives a nonzero term of degree s+n−1>0 in the Wronskian, impossible.

For alpha=j/n not an integer normalize H_alpha=alpha F_j. At every root r of R its value is −1/R'(r), independent of alpha. At that root write R=Σ_(i>=1)r_i z^i and H_alpha=Σ_(h>=0)f_h(alpha)z^h, z=w−r, r_1≠0. The local equation R H_alpha'−alpha R'H_alpha=alpha gives for h>=1
    (h−alpha)r_1 f_h =
        − Σ_(i=2)^(h+1) (h+1−i−alpha*i) r_i f_(h+1−i).
Let D_h(alpha)=∏_(s=1)^h(s−alpha), D_0=1. By induction D_h f_h is a polynomial in alpha of degree <=h: multiplying the recurrence by D_(h−1) converts every lower jet numerator into degree <=h−1, then its explicit affine factor adds at most one. In particular for each h<=l−2, D_(l−2) f_h is a polynomial in alpha of degree <=l−2. Its coefficients depend on the named root r but the DEGREE bound does not.

For l>=2, choose the nonzero Vandermonde annihilator λ_i of powers 0,...,l−2 on the distinct alpha_i=j_i/n. Every λ_i is nonzero (explicitly λ_i proportional to 1/∏_(k≠i)(alpha_i−alpha_k)). Then
    T(w)=Σ_i λ_i D_(l−2)(alpha_i) H_(alpha_i)(w)
has zero jets of orders 0,...,l−2 at each of the n roots simultaneously. Hence R^(l−1)|T. Its degree is exactly j_l: all other terms have distinct lower degree and the last coefficient is nonzero (alpha_l is nonintegral). Therefore j_l>=n(l−1); the equality is a forbidden multiple of n, giving the asserted sharp bound. For l=1 the assertion is trivial.

There is an additional graded witness: these canonical interpolated combinations have actual multiplicity l−1 at every root in the sense of divisibility, rather than just vanishing at an unordered root set. This applies to any finite subset of I(R), not only a low-degree scan.

## 2. Two adjacent grades in one phase force a binomial

By translation depress R (coefficient w^(n−1) zero). For an admissible j the monic polynomial G_j is the polynomial part of R^(j/n) at infinity. This follows since the highest-degree coefficient equation uniquely determines all lower terms; the truncation has Wronskian degree at most n−2, and any lower-degree change would first have degree >=n−1. Since the Wronskian is a nonzero constant, its tail begins at w^(1−n):
    R^(j/n)=G_j+a w^(1−n)+b w^(−n)+...
with a≠0 and c_j=R G_j'−(j/n)R'G_j=(j+n−1)a by direct leading-tail comparison. The polynomial part at j+n is therefore
    G_(j+n)=R G_j+a w+b.
Its Wronskian at exponent alpha+1 is
    c_j R+a R−(alpha+1)(aw+b)R'
      =(alpha+1)[n a R−(aw+b)R'].
For admissibility the expression in brackets must be constant. Because R is depressed, the coefficient w^(n−1) gives b=0. Then the coefficient of every intermediate w^k,1<=k<n is (n−k)a times the corresponding R coefficient. Thus all intermediate coefficients vanish. Since R squarefree its constant is nonzero. Undoing the translation proves the shifted binomial condition. For the binomial case the first omitted term in R^(j/n) has exponent j modulo n minus n if j is not a multiple of n, and is nonzero by the generalized binomial coefficient. It yields a constant Wronskian exactly when the exponent is 1−n.

## 3. Primitive weighted top monic Keller application, all degrees at once

Let P(y,x)=y^n+Σ_(i=2)^n a_i(x)y^(n-i) monic depressed, at least one coefficient nonconstant. Set rho=max_i deg(a_i)/i>0 and R(w) its normalized weighted leading polynomial under y=x^rho w. Assume R not a proper polynomial power. This is automatic at prime n since the depressed nontrivial leading form cannot be an nth power (the linear factor would have zero translation, hence R=w^n contrary to at least one equality coefficient).

For a polynomial mate Q with nonzero x-only J=P_x Q_y−P_y Q_x, formal v=P^(1/n) gives ∂_x Q|v=−J/P_y. Every nonnegative v-grade is constant; Q is the y-polynomial part of a constant polynomial in v. Remove commuting grades divisible by n. Let j be largest remaining grade. Its weighted leading term is x^(j rho) G_j(w), where G_j is the polynomial part of R^(j/n). The top weighted bracket is
    n rho x^((n+j−1)rho−1)[R G_j'−(j/n)R'G_j].
This cannot vanish since R primitive and j not divisible by n: otherwise G_j^n proportional to R^j forces R a proper power by unique factorization. It must be a nonzero constant in w, since the entire bracket is x-only. Thus j∈I(R), and deg_x J=(n+j−1)rho−1 exactly. A repeated-root primitive R has zero x-only image.

The degree set of possible nonzero x-only responses consequently satisfies the two universal grade restrictions above. Furthermore a constant nonzero bracket forces (n+j−1)rho=1. Some nonconstant coefficient implies rho>=1/n, thus j=1 and rho=1/n. All a_i for i<n are constant, while a_n is linear. P is then a coordinate with mate y, and every constant mate differs from a multiple of y by a polynomial in P. This is an elementary weighted proof for the primitive-top monic cone, including all monic prime degrees, not for arbitrary composite powers or nonmonic top. It recovers the already known simple cases without purporting to solve Jacobian conjecture.

## 4. Exact controls and historical mechanisms

Over F1009, 11,800 exact grade controls (118 depressed polynomial plans, n=2..8, all j<=100) verified both grade density and adjacency rigidity; plans include binomial, linear-perturbed nonbinomial, and random fixed-seed general forms. No characteristic-zero inference rests on the finite sweep.

* [Witt collision multiplicity decoding](https://github.com/eliottcassidy2000/abstract-structures/blob/b7c82a4c3195ae7b8b1d7acd6eed4cf9dc5cb0e7/abstract-concepts/witt-collision-multiplicity-decoding-sharp-jet-threshold.md) inverts the Vandermonde on named directions before dividing the actual digit. Here its dual annihilator cancels whole root jets, after clearing the grade-dependent denominators, and forces an n-fold degree cost per added grade.
* [Equal-degree cycle ratios in graded banks](https://github.com/eliottcassidy2000/abstract-structures/blob/b7c82a4c3195ae7b8b1d7acd6eed4cf9dc5cb0e7/abstract-concepts/equal-degree-cycle-ratios-in-graded-banks.md) preserves relations between products of equal grade even when individual seed degrees carry no field extension. Comparing G_(j+n) to R G_j keeps the omitted linear/constant residual rather than assuming another independent grade exists.
* [Vandermonde cube facet gap and hidden line laws](https://github.com/eliottcassidy2000/abstract-structures/blob/b7c82a4c3195ae7b8b1d7acd6eed4cf9dc5cb0e7/abstract-concepts/vandermonde-cube-facet-gap-and-hidden-line-laws.md) separates a rigid carrier from the remaining laws on it. Both binomial and nonpure linear-perturbation shapes saturate the same grade density, but the adjacency gate distinguishes their actual phase geometry.

The next problem is to classify grade sets attaining density 1/n, and extend the weighted top argument across proper-power leading shapes where two different Laurent grades can share the same effective weight.
