# A 2.16× nonnegative-window obstruction for conductor-three Dirichlet GRH

Assume \(\operatorname{GRH}(L(s,\chi_{-3}))\). Let \(K\not\equiv0\) be nonnegative, \(C^1\), piecewise \(C^2\) with finitely many smooth pieces and bounded piecewise second derivative, and supported in \([1/R,1]\). If \(R\le2.16\), then
\[
                  \sum_p\chi_{-3}(p)p^{-2}K(N/p)>0
\]
for arbitrarily large integers \(N\). This improves the [rectangular 1.805 obstruction](grh_chi3_window_psd_barrier_20261210.md); the [3.09 constructive algebraic window](grh_chi3_narrow_algebraic_window_20261210.md) is unchanged. No signed-kernel obstruction or sharpness at 2.16 is claimed.

The proof transfers the [beta weighted-slab method](grh_chi4_slab_psd_width_20261210.md), but the new certificate uses **split integer sums** rather than scanning its vertices or differences individually. A large slab of 68,224,593 vertices is certified by paired half lists; its Rayleigh sums are computed by polynomial interval moments of the same split.

## The frequency and width witnesses

Take \(g_1,\ldots,g_8\) to be the positive zero ordinates numbered \(1,2,3,4,6,9,10,14\) in the [Platt–LMFDB data](https://www.lmfdb.org/L/download_zeros/1-3-3.2-r1-0-0), with its [accuracy and completeness guarantee](https://www.lmfdb.org/L/1/3/3.2/r1/0/0/Reliability). Use \(c_i=\lfloor10^5g_i\rfloor\), \(A=9740000\), and the rational taper \(T(0),\ldots,T(5)=(100,97,87,71,50,26)\). For \(n\in[-5,5]^8\cap\mathbb Z^8\) put
\[
 f(n)=\Big(A^2-\big(\sum_i c_i n_i\big)^2\Big)_+\prod_i T(|n_i|),
\]
and put \(f=0\) outside this cube. Its physical frequency support \(\lambda_n=\sum_i n_i g_i\) is in \((-97.4004,97.4004)\); all relevant differences lie below 195.

The [exact replay](../../04-computation/experiments/grh_chi3_slab_width_20261210.js) proves that support frequencies are distinct and that the only nonzero differences equal to zero ordinates are the signed single-axis steps. It also computes the Rayleigh correlations \(w_i=\sum_n f(n)f(n+e_i)/\sum_n f(n)^2\). They are strictly larger coordinatewise than the moduli of
\[
                (0.9585,-0.8773,-0.4184,0.9301,-0.5300,0.3956,-0.2204,0.0174).
\]
Call these signed decimals \(d_i\); they are exact rationals. The same certificate gives
\[
                         \sum_i d_i\cos(g_i t)>0.252
                  \quad (|t|\le \tfrac12\log(2.16)).
\]
It uses 2,049 rational interval comparisons and the second-derivative bound \(10000\) to control the interior of each interpolation cell.

Under eventual nonpositivity at the integers, the [conductor-three Bohr argument](grh_chi3_window_psd_barrier_20261210.md) makes every finite spectral-difference matrix positive semidefinite, with diagonal \(1/2\) from the prime squares and normalized coefficient \(a_{g_i}=M(3/2-i g_i)/M(3/2)\) on each axis. The signed-coordinate phase choice in the [weighted slab inequality](grh_chi4_slab_psd_width_20261210.md#1-a-weighted-slab-form-of-the-bohr-obstruction) then gives \(\sum_i w_i|a_{g_i}|\le1/4\). But the coefficients are the Fourier transform of a nonnegative log probability measure; translate it to \([-\tfrac12\log R,\tfrac12\log R]\) without changing moduli. Integrating the uniform cosine bound contradicts that budget. The integer-sign and absolute zero-sum steps are those of the original lower-bound proof; nothing assumes zeta RH or independence of all zero ordinates.

## How the large certificate stays small

For separation, enumerate each four-coordinate half of differences in \([-10,10]^8\): each list has only \(21^4\) entries and an integer address. Sort their coarse \(10^{-12}\)-scale centers. For each of the 110 positive interval targets below 195 and its negative, and for zero, a two-pointer sweep tests all possible pair sums. The coarse width is the sum of absolute difference coordinates plus one. For the few coarse overlaps the stored addresses reconstruct the actual difference vector, and an outward recheck using the finer \(10^{-18}\)-scale Platt intervals resolves them. The only surviving candidates are the zero vector and the 16 signed coordinate axes. The next positive zero is above 195, so no high-ordinate assumption enters.

For correlations, split a slab coordinate sum \(S=x+y\) into the same two halves. For the denominator the summand's scalar factor is \((A^2-S^2)^2\) on \(-A<S<A\). For axis \(i\), with \(\delta=c_i\), the numerator scalar factor is \((A^2-S^2)(A^2-(S+\delta)^2)\) on \(-A<S<A-\delta\); in the taper replace the factor at coordinate \(i\) by \(T(|n_i|)T(|n_i+1|)\) and omit its upper boundary. In both cases the scalar factor is a degree-four polynomial. For each value \(x\) in the left list, the relevant right list is an interval in sorted order. Store prefix sums of the right weights times \(1,y,y^2,y^3,y^4\); binomial expansion recovers the exact polynomial sum over that interval. Neither the tens of millions of slab vertices nor all formal pair differences have to be materialized.

This preserves one finite certificate while allowing big cancellation between integer basis coordinates. [S251's flank compiler](../../00-navigation/S251.md) suggested splitting the address before assembling the boundary; [S269's separate digit readouts](../../00-navigation/S269.md) suggested coarse screening followed by exact refinement; [S270's compiled queries](../../00-navigation/S270.md) suggested taking polynomial moments over an interval rather than enumerating its points. The lower-width conclusion is conditional and local to this character.
