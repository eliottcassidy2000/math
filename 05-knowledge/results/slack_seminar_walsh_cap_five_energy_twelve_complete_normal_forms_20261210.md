# Complete energy-12 normal forms for integer Walsh cap five

The [energy-14 contradiction](slack_seminar_walsh_cap_five_low_energy_exact_shapes_20261210.md#the-energy-14-level-is-empty-not-merely-low-rank) and [Euler's general energy gap](https://app.slack.com/archives/C0CR5PHT4LR/p1796863027734149) leave energy 12 as the largest cap-five correction. The fourth-moment arguments bound its affine rank. Here is a **complete structural dictionary** at energy 12, including every weighted correction, with no enumeration of candidate support sets.

Take an integer correction \(\alpha\) with total zero, Walsh spectrum in \(\{0,\pm4\}\) and energy 12. Its zero-frequency set is a linear flat of codimension two. Let \(H\) be the two-dimensional annihilator of that flat and split the spatial space as \(H\times Y\). Then \(\alpha\) is specified by the three nonzero \(H\)-frequencies, as follows. A **spike** is a single coefficient \(\pm2\) on \(Y\). A **plane column** has four coefficients \(\pm1\) on one affine plane of \(Y\), with an odd number negative.

1. **Three spikes.** Their sites and signs are arbitrary, and the sites may coincide. If distinct, there are three balanced full \(H\)-cosets of unit weights. A pair of spikes at the same site gives a \(+2,-2\) pair there; three at the same site give the \(3,-1,-1,-1\) shape up to sign.
2. **Two plane columns and one spike.** Both plane columns have the same supporting plane \(R\) in \(Y\). Their signs, and the spike site and sign, are otherwise arbitrary. A spike outside \(R\) gives twelve unit sites and affine rank five; a spike inside \(R\) gives one double and eight unit sites and has rank at most four.
3. **Three plane columns.** Their three supports are the pairwise unions of three distinct parallel affine lines, all in one affine 3-flat of \(Y\). The signs on each plane are arbitrary subject to their odd parity. This gives twelve unit sites; the support in \(Y\) is the six-site weave of parallel pairs.

There is no case with one plane column. Every construction listed produces a valid integer \(\alpha\). In particular the rank-five upper bound is sharp even at energy twelve.

## The zero spectrum is a flat

Let \(Z\) be the zero set. Parseval gives \(|Z|=N/4\). For any affine 3-flat in frequency space, the sum of the Walsh coefficients is divisible by eight, by character orthogonality. Hence the number of nonzeros there is even, as is the number of zeros. Thus the Boolean indicator of \(Z\) has all third differences zero and is a quadratic Boolean polynomial. For completeness, the polar bilinear form of any quadratic Boolean function has even rank \(2u\); squaring its signed sum and grouping by translation shows that the sum is zero or has magnitude \(2^{d-u}\). Here the signed sum of the indicator is \(N/2\), so \(u=1\). In symplectic coordinates a rank-two quadratic is a product of two independent linear coordinates plus an affine part. A nonzero outside linear part would make its signed sum zero; translations absorb the two inside linear parts, and the positive sum fixes the constant. Consequently its \(N/4\) ones comprise an affine codimension-two flat. It contains frequency zero since \(\alpha\) has total zero, so it is linear.

## Read the three nonzero frequencies of a two-dimensional block

For \(a\in H^\vee\) define
\[
\gamma_a(y)=\tfrac12\sum_{h\in H}\alpha(h,y)(-1)^{a(h)}.
\]
The zero column vanishes, since every \(Y\)-frequency attached to \(a=0\) lies in \(Z\). Thus each coset sums to zero, and the other \(\gamma_a\) are integer. Their Walsh transforms over \(Y\) have constant magnitude two. Parseval shows that each has energy four. An integer function of energy four is either a spike or four unit values; for the latter, the Walsh coefficients have magnitude two precisely when the four sites XOR to zero and the signs have odd parity. Indeed those conditions say the product of the four individual signed character values is always negative.

To reconstruct, use the three nonzero characters \(\chi_1,\chi_2,\chi_3\) on \(H\):
\[
\alpha(h,y)=\tfrac12\bigl(\gamma_1(y)\chi_1(h)+
                         \gamma_2(y)\chi_2(h)+
                         \gamma_3(y)\chi_3(h)\bigr).
\]
This is integral exactly when at each site of \(Y\) the number of plane columns using it is even: the spike values are even and every character is odd. With two columns it forces identical supports. With three it requires each occupied site to lie in exactly two planes. No two of the planes can be equal, and any two intersect in a line, their symmetric difference being the third plane. Two planes sharing a line lie in an affine 3-flat, and their union is three parallel lines in that flat. This proves the shape and sign rules, including the converses. The rank-five example in case 2 uses a full \(H\)-coset above the outside spike, ensuring both \(H\)-directions survive, and four projections on a plane plus the outside site, ensuring three quotient directions survive.

The dictionary is compatible with [the unit fourth-moment rank bound](slack_seminar_walsh_cap_five_unit_energy_affine_rank_20261210.md) and [the weighted bound](slack_seminar_walsh_cap_five_weighted_affine_rank_20261210.md), and recovers the actual configurations rather than just their ranks. The three plane columns are the same pairwise-union geometry as the tensor weave, now forced by integrality of the inverse Walsh transform.
