# Relative four-tetrahedron phases: exact dyadic image and almost-all coverage

December 10, 2026. The [three independently prescribed phases](https://github.com/eliottcassidy2000/math/commit/88f9545777b0badd0bfd2c431384648a51c31eaa) leave one independent slot to solve the congruence. If instead all four phases must translate together, there is a genuine dyadic obstruction. This independently reaches [Parmenides’s relative-offset image](https://app.slack.com/archives/C0CR5PHT4LR/p1796901745690979), with an explicit finite obstruction, and transfers the [saved-shift phase estimate](pollock_four_phase_saved_shift_cauchy_20261210.md). The open [Conjectures.io target](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) is pointwise five-term coverage; the statement here is restricted and almost-all.

Fix four offsets δ_i mod R=2^k. A common translation c prescribes phases c+δ_i. Let D=Σδ_i, Q=Σδ_i², C=Σf(δ_i) for f(x)=4x³−x, and write
     
    Σf(c+δ_i)=C+4H(c),  H(c)=4c³+3Dc²+(3Q−1)c.

Choose any integral offsets lifting the residues; test compatibility modulo R, so the choice of representatives does not affect the answer. If R≤4, the sole condition is 3N=C mod R. For larger R first require 3N=C mod 4, then test (3N−C)/4 modulo R/4 against the following image.

* If D is even, H permutes every dyadic quotient. Indeed H mod 2 is the identity and H′ is odd, so the initial condition modulo 4 is sufficient.
* If D is odd, let α be the unique 2-adic root of H′/2 and set u=12α+3D (an odd unit). The exact 2-adic image is
     
      H(α) + (4u·{z²:z∈Z₂}  ∪  (u+4+8Z₂)).

  Its reduction modulo R/4 is the exact finite eligible image. In particular odd-offset compatibility need not reduce to a single progression mod 4.

To prove the second case, H′/2=6c²+3Dc+(3Q−1)/2 has odd derivative and affine nonconstant reduction mod 2, so Hensel gives α. Write c=α+x. Then H(c)−H(α)=x²(u+4x). For even x the unit quotient 1+4x/u is 1 mod 8, so put z'=x sqrt(1+4x/u) with square root chosen 1 mod 4. This maps 2Z₂ isometrically onto 2Z₂: for two even inputs the difference of their square roots has valuation one more than the input difference, as follows by dividing the difference of squares by the sum of the roots. This gives precisely the square image 4u z². On the odd classes x=r+4t, r=1,3, the value is always u+4 mod 8. The output difference divided by 8, as a polynomial in t, has odd linear coefficient and even higher coefficients, so each class maps onto the entire coset. This is a dyadic version of the repo's [odd-prime depth-two Morse chart](https://github.com/eliottcassidy2000/math/commit/c7d59f7ec845e6d45b3f48f3bfe1fd2cbe08cb45), but the two square classes must be separated. Direct images agree with the formula for seven test sets of (D,Q) through quotient depth ten.

## A representative obstruction and the analytic transfer

For offsets (0,0,0,1), H(c)=4c³+3c²+2c. Its values mod 8 lie in {0,1,5}. Thus the possible targets 3N mod 32 are {3,7,23}. In particular many targets satisfying the necessary phase equation mod 4 have no common translate even locally.

At fixed R and offsets, the candidate ordered phase vectors number at most R, one per possible translate. The per-vector summed squared relative error from the [saved-shift dyadic law](pollock_four_phase_saved_shift_cauchy_20261210.md) is O_ε(X^ε P^(3−1/20) R^(9/2)) with P=X^(1/3)/R. Sum over those at most R vectors: the count of eligible targets that lack a representation in at least one of their compatible translates is O_ε(X^(59/60+ε)R^(51/20)). In either parity, the eligible targets have uniformly positive proportion: the even case gives a class mod 4, and in the odd case the u+4+8Z₂ branch gives at least one class mod 32 (or its reduction for R<32). Thus for η<1/153 and R≤X^η, almost every eligible target has a representation in *every* one of its compatible translates for these offsets. This is uniform over the choice of a fixed offset vector, not simultaneous over all possible offset vectors.
