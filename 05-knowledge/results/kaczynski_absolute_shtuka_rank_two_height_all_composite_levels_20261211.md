# The rank-two marked height law is exact through arbitrary composite levels

Combine the [prime-power rank-two formula](kaczynski_absolute_shtuka_symplectic_marked_arch_height_law_20261211.md) with the [multprime symplectic bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796972102219249). Choose a uniform free rank-one Lagrangian summand U over Z/d, d≥2, and Λ={x∈Z²:x mod d∈U}. For every 1≤R<√d there is an exact formula
  P(λ₁(Λ)≤R)=Σ_(s|d) f_d(s) N(R/s),
  N(Y)=#{primitive integer vectors modulo sign of norm ≤Y}, with N(Y)=0 if Y<1.
Here f_d is a product of simple local distributions described below. Uniformly for 1≤R<√d it follows that
  P(λ₁≤R) = (3/π)R²/d + O(R log(2R) τ(d)/d).
In particular for each fixed 0<t<1 the probability tends to 3t²/π at R=t√d **along every sequence of composite levels**, not only prime powers. This is a marked finite-model result in one archimedean frame.

For a primitive integer direction w up to sign, the least positive multiplier s placing it in Λ divides d. The CRT identifies this random divisor with independent p-parts p^a, and for p^k||d their cumulative distribution for j<k is
  P(a≤j)=p^(j−k)/(1+p^−1),    P(a≤k)=1,
since the test at j is containment of a primitive vector in a uniform depth-(k−j) line. Thus f_{p^k}(0)=p^(−k)/(1+p^−1) in exponent notation, for 1≤j<k it is p^(j−k)(1−p^−1)/(1+p^−1), and at j=k it is 1/(1+p^−1). Multiply in p. A direction contributes precisely when s||w||≤R; two distinct primitive directions cannot both contribute because the determinant of any corresponding Λ-vectors is divisible by d and has magnitude ≤R²<d. This proves the exact formula.

The local distributions have two useful moment identities:
 Σ_j f_{p^k}(j)p^(−2j)=p^(−k),    Σ_j f_{p^k}(j)p^(−j)≤(k+1)p^(−k).
For the first, after extracting p^(−k)/(1+p^−1) the bracket is 1+(1−p^−1)Σ_(1≤j<k)p^(−j)+p^(−k)=1+p^−1 exactly. For the second, the bracket is 2+(k−1)(1−p^−1)≤k+1, and dropping the denominator only increases it. Consequently E s^(−2)=1/d exactly, whereas E s^−1≤τ(d)/d. Use N(Y)=(3/π)Y²+O(Y log(2Y)) for Y≥1, by disk counting and primitive Möbius inversion. Extending the main sum to s>R costs at most R E s^−1 since R²/s²≤R/s there. The remaining disk error is ≤O(R log(2R) E s^−1), giving the uniform formula. At irreducible comparison levels this gives an exact common-frame finite test; it does not yet show which of these phase marks are realized by arithmetic transport.
