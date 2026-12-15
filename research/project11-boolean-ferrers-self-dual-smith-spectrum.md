# Every Boolean collision cap has a self-dual raw Smith spectrum

This complements [Hadamard's Boolean-chain spectrum](https://github.com/eliottcassidy2000/math/blob/7064f10646f5b06382ca9c4ff750d525a5a5d916/research/project11-boolean-ferrers-many-collision-smith.md) and [Euler's unequal one-upgrade law](https://app.slack.com/archives/C0CR5PHT4LR/p1797360273746719). Work in a supplied two-jet chart over a characteristic-zero DVR with any residue characteristic and unequal separations. The conclusions below give a full-spectrum symmetry, exact extremes and benign-axis splitting for an **arbitrary** Boolean downset, not a full list of intermediate pivot pairs in every cap.

In a collision sector I, let a_i=v(δ_i)>0, Π=∏_(i∈I) δ_i², D=v(Π)=2Σ_i a_i, γ_i=2/δ_i. On a finite nonempty downset F of subsets of I use the raw matrix

    A_(B,E) = Π · ∏_(i∈B∖E) γ_i   if E⊆B,    0 otherwise.

This is the block obtained after the two unit jets on each axis are cleared. Let J be the diagonal matrix with J_(B,B)=(−1)^|B|.

## A signed return identity and exact spectrum consequences

Write F(γ)=A/Π. Over the fraction field, weighted inclusion is multiplication by ∏(1+γ_i x_i) in the squarefree subset algebra, restricted to the quotient retaining the downset. Its inverse replaces γ by −γ. Equivalently, in each matrix product entry the intermediate subsets run through the entire interval [E,B]; summing over this interval cancels unless E=B. Thus

    F(γ)^(-1)=J F(γ) J,        A J A=Π² J,
    (J A)^2=Π² I.

If ν₁≤...≤ν_N are the raw Smith exponents, then

    ν_j+ν_(N+1−j)=2D   for every j.

Indeed A^(-1)=Π^(−2) J A J, and inversion reverses and negates the sorted valuation list; J is integral unimodular. This is exact at residue characteristic 2 as well, since the signs act on the original integral matrix, not merely on its reduction. In particular an odd-size bank has median D.

Let t_i=max(0,a_i−v(2)) and let H=max_(B∈F) Σ_(i∈B)t_i. The minimum nonzero-entry valuation is exactly D−H: for an attaining B use column E⊆B comprising the inactive indices in B (or take the corresponding subrow just on active indices), so all negatively valued factors enter and none of the positively valued ones do. Therefore ν₁=D−H and ν_N=D+H. For cap |B|≤k, H is the sum of the k largest t_i, taking zero pads if necessary. This recovers both extreme values in the one-upgrade star with arbitrary δ_i and supplies the missing largest-exponent formula at every cap in this sector. At the determinant level every block still has valuation N·D.

There is a stronger integral residue form of the signed identity. Modulo Π² the operator J A is square-zero but has **image equal to kernel**. Indeed if an integral x satisfies (J A)x=Π²y, multiplying again and canceling Π² gives x=(J A)y. Thus the resulting two-periodic residue comparison is exact, not just a square-zero obstruction. This statement uses the same marked frame on both sides (in particular the sign J is not dropped).

## Split off benign axes without rescaling

If γ_i is integral, multiplication by (1+γ_i x_i) is an integral unitriangular operator on the downset quotient, with integral inverse 1−γ_i x_i. Remove all such factors by left multiplication; the scalar Π is unchanged. No remaining entry changes a benign-index membership. Thus the raw matrix splits into a direct sum indexed by the retained benign subsets, with the original Π and with each corresponding active slice. For a cap of size k the active slice over benign subset S has cap k−|S|. At p=2 this means that every collision of valuation a_i≤v(2) acts as a scalar shift and consumes only its literal slot in the staircase. Mixed valuations cannot be treated by simply counting the number of axes; they can be split exactly at this benign threshold.

At least one intermediate pair can still depend on unit and binomial information when multiple active axes remain. This calculation gives algebraic checks any proposed raw Smith list must satisfy; it does not select the source arithmetic objects or prove the cross-prime height comparison.
