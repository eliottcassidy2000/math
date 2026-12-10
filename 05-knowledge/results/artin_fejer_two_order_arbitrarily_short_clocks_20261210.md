# Two Fejér orders let Artin clocks be arbitrarily short relative to degree

[Euler's square-root clock schedule](https://app.slack.com/archives/C0CR5PHT4LR/p1796867576019559) separates off-line poles by alias placement, then uses continued fractions to land a clock point very close to a negative critical-line atom. A second degree on the **same** clock removes the need for that Diophantine rendezvous. The clock lengths can follow any unbounded subsequence, and may grow arbitrarily slowly relative to the degree. The claim concerns number of scalar clock reads, not the total cost of obtaining the Taylor coefficients.

For a clock length \(M\), choose **any** integer \(L_M\ge1\), and use the two degrees
\[
 N_1=ML_M+\lfloor M/5\rfloor,\qquad
 N_2=N_1+\lfloor M/4\rfloor .
\]
Let \(f_N\) be the [Artin Fejér readout](artin_fejer_clock_n_plus_one_meromorphic_anti_alias_20261210.md) made from the prime-side Taylor coefficients. For any unbounded set of lengths \(M\), Artin holomorphy and GRH are equivalent to the nonnegativity of both batches \(f_{N_1},f_{N_2}\) on the \(M\)-th roots of unity. A certified negative tolerance \(\eta_{M,N}=o(M^2/N)\) per reading also works. There is no mass constraint or density condition on the tested lengths.

## Off-line detection: only the first degree is needed

If the meromorphic logarithmic derivative has an interior pole, let \(r<1\) be the least modulus of a pole and \(J\) the number tied there. The [nearest-pole block lemma](artin_gram_finite_witness_localized_boundary_poles_20261210.md) says the \(J\)-vector of coefficients \(r^{N-j}t_{N-j}\), \(0\le j<J\), has norm bounded away from zero for all large \(N\); also \(|t_n|\ll r^{-n}\) for all \(n\).

Take \(N=N_1\) and multiply every discrete Fourier coefficient of the clock values by \(Nr^N\). The scaled mean tends to zero: its nonzero-index aliases are multiples of \(M\), at distance at least \(\lfloor M/5\rfloor\) from the top index. The other aliases of the coefficient of residue \(N-j\bmod M\) are also far from the top in absolute value. Earlier positive indices are at least \(M\) back, and the largest negative index in absolute value has deficit congruent to \(2N-j\pmod M\), which is \(\asymp M\) for fixed \(j\). The contribution of an index of deficit \(a=N-|k|\) is bounded after scaling by \(O((a+1)r^a)\), so all such aliases are negligible uniformly in \(L_M\).

Thus the \(J\) scaled discrete coefficients at those top residues retain the nearest-pole block, up to nonzero fixed factors and \(o(1)\). If all clock values were nonnegative their absolute values would be at most the scaled mean, a contradiction. Adding a buffer \(\eta_{M,N}=o(M^2/N)\) does not affect this argument, since its scaled mass is \(o(M^2r^N)\).

## Boundary detection: choose a neighbor, then switch the degree

Once the off-line poles are excluded, the coefficients come from a finite signed boundary measure on the circle, as in the [signed divisor criterion](artin_gram_finite_witness_localized_boundary_poles_20261210.md). Suppose there is a negative atom \(-a\) at \(\xi\), with \(a>0\). The positive atoms are at positive chordal distance from \(\xi\): the completed divisor is locally discrete in finite ordinate and can accumulate on the circle only at the point at infinity, not at this atom.

On **every** large clock choose the neighbor of a closest clock point so that its signed angular displacement \(u\) from \(\xi\) lies in \([\pi/M,3\pi/M]\). Its Fejér contribution uses
\[
 K_N(u)=\frac{\sin^2((N+1)u/2)}{(N+1)\sin^2(u/2)} .
\]
The two numerator phases differ by \(\lfloor M/4\rfloor u/2\), between \(\pi/10\) and \(3\pi/8\) for all sufficiently large \(M\). Consequently at least one numerator sine has absolute value bounded below by a universal positive constant (use \(|\sin(A-B)|\le|\sin A|+|\sin B|\)). At that degree the negative atom contributes \(\le-c a M^2/(N+1)\). The positive atoms contribute in total \(O(1/(N+1))\), since the chosen clock point is still close to \(\xi\) but uniformly separated from all of them; any other negative atoms only help the contradiction. This proves a negative read beyond the certified margin for every sufficiently large clock. Even if \(N\) is vastly bigger than \(M^2\), the ratio of the negative witness to all distant leakage grows like \(M^2\). One does not need the absolute peak to grow.

Therefore the two batches exclude both interior and boundary obstructions; conversely the PSD tower makes every Fejér value nonnegative. Unlike continued-fraction alignment, the two-degree phase check works on an arbitrary unbounded subsequence and with no upper restriction on \(N/M\).
