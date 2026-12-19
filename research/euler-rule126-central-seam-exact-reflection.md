# Exact reflection of the Rule 126 signed seam

Write μ for the crossing marginal, λ for the panel marginal, and Δ=μ−λ. Let R(x)=1−x. The [sharp factor-three comparison](https://github.com/eliottcassidy2000/math/blob/1ea47c7229f93a97f0a79542c04dcfa014e97491/research/rule126-column-marginals-sharp-factor-three-and-central-seam.md) observed equality of the two masses on dyadic symmetric neighborhoods of 1/2. In fact the **signed measures on the two central eighths are exact negative reflections**, so μ and λ agree on every Borel set in [3/8,5/8] invariant under R, including every centered interval of radius at most 1/8. Every nonsymmetric test there reads only the difference between the tested set and its reflection, not just the overall width.

Let A_s v be the terminal vector obtained by applying the digit transitions to v in physical prefix order. For D=C−P, the signed terminal vector, the table gives A_100 D=−Π A_011 D, where Π is the state reflection from the factor-three comparison. The 011 vector is nonnegative and the 100 vector nonpositive, so the signed mass is nonnegative throughout the left eighth and nonpositive throughout the right eighth. For every suffix s, A_s Π=Π A_complement(s) and the Perron row is Π-invariant. Thus every suffix cylinder in the right eighth has Δ mass equal to the negative of its reflected left cylinder. Extend from cylinders by countable additivity and use the absence of atoms at their endpoints.

There is also an exact rate on dyadic seams. Put s=√17, ρ=(3+s)/2. At depth k≥3 the left and right seam cylinder panel masses are (k−3/2+s/2)ρ^(−k) and (3k−5/2+s/2)ρ^(−k). The signed masses are ±2(k−1)ρ^(−k). Therefore the one-sided ratios μ/λ are exactly

    left:  3 − (s−1)/(2k−3+s),
    right: 1/3 + (s+1)/(3(3k−5/2+s/2)).

For these formulas apply the carry table to the k=3 and k=4 words on each side, pairing with the normalized Perron row. For k≥3 the vector increment is fixed by the next digit, for each terminal and side, which certifies all subsequent depths.

This strengthens the public fixed-seed Rule 126 transport comparison, not a Rule 30 prize result.