# A dual flow certificate for the sign-balanced homogeneous Hall read

The [pinned orthant decoder](https://github.com/eliottcassidy2000/math/blob/3420eec97fcb08d343edffeaa353a9d90aa16961/research/erdos600_hall_affine_pinned_decoder_submodular_orthants_no_alphabet_20261214.md) treats general offsets by submodular minimization. In the sign-balanced **unpinned, homogeneous** setting, a cheaper LP gives a short explicit lower certificate that retains all inconsistent magnitude ratios. It is a generalized flow, not ordinary conservation after a magnitude gauge.

Switch signs so every two-parent row reads \(a_e x_u-b_e x_v\) with \(a_e,b_e>0\); add nonnegative unary exit tolls \(d_v|x_v|\). Let positive \(m_v\) be the source masses. Define the marked divergence of an edge vector \(f\) by
$$
(\partial_g f)_v=\sum_{e:\,v=u_e}a_e f_e-\sum_{e:\,v=v_e}b_e f_e .
$$
Then the exact optimum leakage ratio is
$$
\max\{\lambda:\ \exists f,\ |f_e|\le1 \text{ for each named row},\quad
d_v+(\partial_g f)_v\ge\lambda m_v\text{ for all parents}\}.
$$
This holds for arbitrary rational weights and parallel rows, with polynomial-bit primal and dual witnesses.

Indeed componentwise magnitudes cannot increase any exit difference and preserve the norm and tolls. Thus normalize a nonnegative \(x\) by \(\sum_v m_v x_v=1\). Each absolute difference is the support function of \([-1,1]\), so the leakage is the maximum of \(\sum_v[d_v+(\partial_g f)_v]x_v\) over the edge box. Both feasible polytopes are compact. Linear programming duality (or finite bilinear minimax) exchanges the max and min. Minimizing over the weighted simplex selects its least-priced parent, giving the formula. For each optimal witness pair, positive-mass parents have equality in the divergence bound. A nonzero row difference forces its edge coordinate to the corresponding endpoint of \([-1,1]\); zero-output rows can use an interior edge coordinate to balance the parent costs. This is an exact primal/dual certificate with no magnitude alphabet.

For a concrete inconsistent but sign-balanced example, take the two parallel rows \(|x-y|,|x-2y|\) and unit masses with no tolls. The optimum is \(1/3\), achieved at \(x=2y>0\); a dual witness is \(f_1=1,f_2=-2/3\), yielding divergence \(1/3\) at both parents. Both rows can be retained and paid without solving their incompatible zero equations simultaneously.

This formulation is specific to the homogeneous problem after the sign switch. With pinned shifts, taking absolute values need not improve the objective, so the full orthant decoder is not replaced by this certificate. No Erdős #600 extremal claim is made.
