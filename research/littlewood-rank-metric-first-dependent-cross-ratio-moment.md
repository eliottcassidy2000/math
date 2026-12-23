# The first dependent-kernel term is a four-leg scalar cross-ratio census

The [uniform extension law](littlewood-rank-metric-clique-uniform-extension-law.md) treats dependent-kernel contributions as O(q^{-n}) for fixed marks. Shannon independently proved a stronger version allowing differences of growing rank ([proof](https://github.com/eliottcassidy2000/math/commit/a57fd46bee112d6b0af814e79c61c5e84c012e90)). Here is an exact, rather than asymptotic, first mixed correction. It identifies which prior cross-ratio invariant appears in the first dependent stratum.

Let T_1,T_2,T_3 be n×n over F_q with all pairwise differences invertible, n≥3, D uniform, h_i=dim ker(D−T_i). Define M=−(T_2−T_3)^{-1}(T_1−T_3); both M and M+I are invertible. Write e_λ=dim ker(M−λI) and B(M)=Σ_{λ∈F_q}(q^{e_λ}−1), the count of nonzero eigenvectors over the base field. Then

    E ∏_{i=1}^3 [h_i choose 1]_q
      = P_n / [(q−1)^3 P_(n−3)]
        + q^(−2n) (q^n−1−B(M))/(q−1).

Proof. The independent three-line term is already exact. Any two of the three lines must be distinct: a common nonzero vector would be killed by the difference T_i−T_j. A dependent triple therefore spans a two-plane, with its unique relation having three nonzero coefficients. Work with ordered nonzero generators, then divide by (q−1)^3. There are (q−1)^2 projective relation vectors, each of which normalizes via rescaling generators to x+y+z=0. The transported relation on marked images becomes (T_1−T_3)x+(T_2−T_3)y=0, hence y=Mx. The three lines are pairwise distinct iff x≠0 and x,Mx are independent, which excludes precisely the B(M) nonzero eigenvectors. Each accepted relation and vector gives one distinct ordered triple, and prescribing D on their 2-plane has probability q^(−2n). This proves the formula. Distinct eigenspaces have disjoint nonzero parts, so no overlap correction is needed.

Consequences:
- If the shifts are ordinary scalar matrices, M is scalar and there is no dependent stratum at all: this recovers the uniform scalar law.
- For M with no eigenvalues (e.g. an irreducible degree-n mark), the correction is maximal, q^(−2n)(q^n−1)/(q−1).
- At q=2 every allowed M has no base-field eigenvalue, so the first correction is constant across all admissible quartets. It therefore cannot distinguish the quadratic versus quartic Jordan structure; higher relations must be used. This identifies a concrete first blind spot rather than relying on an analogy.
- For q>2 an entire spectrum of first corrections is possible. For n=1,2 the same dependent count holds; replace the independent term by zero if n<3.

This is precisely the low-order statistic that can differ between two finite marked rank-metric neighborhoods even though both have the same uniform limiting extension probability. It is not the complete invertibility probability, since that uses all mixed moments. The next stratum is four lines in a common 2-plane, where two independent transported relations must hold and a joint pair of difference operators replaces the single M. This connects the old [four-mark off-plane rank spectrum](absolute-shtuka-four-mark-cross-ratio-rank-spectrum.md) to an explicit probabilistic calculation.
