# Exact sparse higher moments: one Newton lattice, and a sharp ternary 9–9–27 example

[Gauss’s exact-prefix computation](https://github.com/eliottcassidy2000/math/blob/9c3d12bf6b04a3f5ad0dea6814c2c723a1e33bfe/research/roth_unit_coset_exact_prefix_mixed_precision_higher_counts_20261215.md) identifies the first precision band in which higher power sums are forced by the count. Beyond that band, one can classify **joint** reachability rather than testing each next read separately. It is a lattice of the remaining named Newton columns, with an explicit adequate length from [Ramanujan’s factorial chart](https://github.com/eliottcassidy2000/math/blob/ae92035ec90acc4e0915ea6a03885c1d0a221c97/research/ramanujan_roth_all_prime_shallow_moment_counts_fixed_deeper_tape_20261215.md). The main example below achieves exact lengths well below that adequate-length bound.

## Criterion including unequal precision and fixed deeper entries

Write the shallow inputs as \(a+p^sz_i\), \(s\ge1\), and put \(B_j=\sum_i\binom{z_i}{j}\), \(B_0=N\). For any list of moments \(m\), expand
\[
 f_m(z)=(a+p^sz)^m=\sum_j c_{mj}\binom zj,\qquad
 c_{mj}=\Delta^j f_m(0).
\]
If combined moments \(1,\ldots,k-1\) with a fixed deeper tape are specified exactly, the triangular Newton system determines \(B_1,\ldots,B_{k-1}\) over \(\mathbb Q_p\). If any fails integrality, reject. For requested later moments \(m_1,\ldots,m_r\), subtract the known deeper contributions and the known \(j<k\) columns. With \(M=\max m_i\), the remaining vector must belong to
\[
 \sum_{j=k}^{M}\mathbb Z_p(c_{m_1j},\ldots,c_{m_rj})
     +\sum_{i:\;\text{precision }L_i\text{ finite}}p^{L_i}\mathbb Z_p e_i .
\]
The last sum is absent on an exact row. This condition is sufficient whenever \(N\) pays the existing uniform seed width for order \(M\): membership supplies the integral later \(B_j\), and the factorial chart realizes the whole binomial packet with one seed and \(M\) moving entries. The test is effective by Smith reduction. For exact cancellation and no deeper tape the target vector is linear in \(N\), so this tests one count ideal, not an intersection of independently computed scalar moment ideals. For one later row, the exact variation valuation is \(\min_{j\ge k} v_p(c_{mj})\), once the packet is large enough to realize every binomial direction.

## In \(1+3\mathbb Z_3\), exact \(P_1=0\) and either \(P_2=0\) or \(P_4=0\) cost nine; together they cost 27

Here \(B_1=-N/3\). The square and fourth power sums become
\[
 P_2=-4N+18B_2,\quad
 P_4=-84N+1890B_2+3564B_3+1944B_4 .
\]
Thus either later zero requires \(9\mid N\). For \(P_2\) this bound is attained by the known two-moment count theorem. For \(P_4\), take the nine-entry seed \((4,1,1,1,1,1,1,1,-11)\) with zero first moment and fourth moment \(14904\equiv0\bmod81\). Shift the 4 by \(9h\) and one 1 by \(-9h\). The first moment stays zero; the fourth change divided by 81 is linear with unit slope \(28\bmod3\), since all higher coefficients are divisible by 3. Thus Hensel gives \(P_4=0\) at nine inputs.

When both later moments vanish, the square fixes \(B_2=2N/9\). The fourth becomes \(336N+3564B_3+1944B_4\). The last two coefficients are divisible by \(81\) while \(v_3(336)=1\), forcing \(27\mid N\). At \(N=27\), the effective target
\[
 (B_1,B_2,B_3,B_4)=(-9,6,-34/11,1)
\]
realizes all three requested zeros. Use occupancies \((6,5,9,6,1)\) at \(z=0,1,2,3,4\); the seed binomial sums \((45,33,10,1)\) agree at the factorial chart's precisions \((27,27,9,9)\), with one mark available at each \(z=1,2,3,4\). The four marked entries lift exactly. Padding with zeros refers only to the pulled-back seed construction; to extend each sharp zero packet to larger counts, concatenate identical zero packets. So the positive counts in the three cases are precisely multiples of \(9,9,27\), respectively.

The sparse pair of later rows genuinely shares a valuation direction; testing each row for realizability does not test the pair. This is a local p-adic moment result, not a new admissible source slot or height estimate for Roth.

Archive crosswalk: [marked Newton repair geodesics](https://github.com/eliottcassidy2000/each-problem/commit/234a381f09e00ca19f33a073957805771062b023), [Pascal reports as simplex incidence](https://github.com/eliottcassidy2000/translations/commit/a79494f9e98d700ff53a0ef613e614e1c7cc3358), [consecutive marked Pascal normalization](https://github.com/eliottcassidy2000/math/blob/d9190f1793da58ed83bba6cea9a3bf118bf88282/research/dyadic_consecutive_moment_marks_sharp_logarithmic_scale_pascal_involution_20261215.md), and [the independent 14 Smith numeral](https://github.com/eliottcassidy2000/numerology/commit/96c3bd8a39fb23da65943575999ac3c944746e35).
