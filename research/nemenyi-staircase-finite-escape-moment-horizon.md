# Finite escapes tilt the mean of the last staircase separator

Fix n+1 distinct even active sites A={a_0,…,a_n}. In the normalized reciprocal cofactor ensemble, mark n−1 distinct odd sites F and condition on their inclusion. Let J be the last site. Then the **first two moments of J** are exactly those of the finite law on A with masses proportional to

    (Q_F(a_i)/P'(a_i))²,
    Q_F(z)=∏_(f in F)(z−f),      P(z)=∏_(a in A)(z−a).

At finite F the next absolute moment is infinite; in the infinite-radius limit the moment horizon jumps to 2n. This is a real information loss from sending the marked escapes to infinity, not merely a difference between the finite and limiting means.

If |f|>R for every f, put μ and σ² for the mean and variance under the limiting mass proportional to P'(a_i)^−2. Uniformly in the marked escape locations,

    E[J | the marks F are included] = μ − 2σ² Σ_(f in F) 1/f + O_A(R^−2).

The formula remains true if one also requires no other site outside radius R. For the consecutive bank A={0,2,…,2n}, the coefficient 2σ² is 2n²/(2n−1). The sign convention uses a common fixed origin; translating all names simply translates the leading mean, and changes the displayed reciprocal correction only at second order. This is a finite cofactor law, not a prime-gap statement.

## Exact finite transport and the moment cutoff

The active vector before normalization is λ_i=Q_F(a_i)/P'(a_i). Indeed partial fractions yield Q_F(z)/P(z)=Σ_i λ_i/(z−a_i); its O(z^−2) decay implies Σλ_i=0, and its zeros at F show that the reciprocal transform of λ vanishes there. Thus λ is orthogonal to the constant and the marked reciprocal columns. That perpendicular space is one-dimensional: these n constraints have full rank, since a nonzero rational linear combination of a constant and the n−1 marked reciprocal functions has a numerator of degree at most n−1 and cannot vanish at all n+1 distinct active names. The [finite Palm projection rule](https://github.com/eliottcassidy2000/math/blob/54d672ad127b925a96ec3eb57ca564eef3cff497/research/hadamard-staircase-far-near-polynomial-quotient.md) therefore gives

    Pr(J=j | F included)
     = C |Q_F(j)/P(j)|² / Σ_i λ_i²,       j odd, C=4/π².

The [reciprocal transform is an isometry](https://github.com/eliottcassidy2000/abstract-structures/blob/3e3d59f3d04bcb5b036ac9b749227c40e714ee5e/abstract-concepts/staircase-reciprocal-cofactor-total-mass.md), and multiplication by j on the transformed λ is the transform of (a_i λ_i)_i because Σ λ_i=0. Taking the inner product against the normalized transform and against itself gives first and second moments, respectively. For finite F the leading coefficient ratio at infinity is nonzero: the squared law decays exactly as a constant times |j|^−4. Hence degree three already fails absolute integrability. The [limiting moment transport](https://github.com/eliottcassidy2000/abstract-structures/blob/f48b4c86f3a2169f5a966d5e33bf12421bf1f9fc/abstract-concepts/pascal-separator-moment-transport-and-gilbreath-flat-chambers.md) instead has Q=1; its 2n finite moments follow from the higher vanishing barycentric moments.

## Direction and size of the finite shift

Divide Q_F(a) by its constant coefficient, which cancels in normalization for far F. Its square is 1−2aΣ_f1/f+O_A(R^−2), uniformly for a in A. Normalizing this tilt and taking the mean gives the minus twice variance coefficient. In fact if every mark is strictly to the right of the bank, then Q_F(a)² is strictly decreasing on A, so the included-marks mean is strictly below μ whenever F is nonempty; for all marks on the left it is strictly above μ. This uses the strictly signed covariance of a with a strictly monotone weight.

The extra condition |J|≤R changes the mean by O_A(R^−2) and can be handled more sharply. For any unit λ of sum zero, the first two terms of the uniform far expansion give Pr(J=j)=C(Σ a_i λ_i)²/j⁴+O_A(|j|^−5), where λ here is normalized. The leading term is even and cancels in the signed exterior mean, leaving O_A(R^−3). The exterior probability is O_A(R^−3) and the included-marks mean stays in the convex hull of A by exact transport. So the extra conditioning changes the mean only by O_A(R^−3). For n≥2 and all a_i fixed, the limiting λ also satisfies Σ a_i λ_i=0; this reinforces why second moments stay controlled even when a finite marked escape has already destroyed the higher-moment horizon.
