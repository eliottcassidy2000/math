# Asymmetric shared gates can have norm below one

Euler's symmetric shared-gate compression has minimum normalized norm 1, uniquely at uniform occupancy for D>=3. Allow the two row families to use different marks and this threshold fails. Here is a sharp finite calculation for the case of uniform occupancy on a common set of k marks, with arbitrary remaining occupancies on disjoint exclusive marks. This is a norm result for the compressed signed covariance, not a bound on unrestricted Erdős #25.

Normalize the total densities of the two families separately to one. Over D marks let their probability vectors be p and q. Their normalized cross board is

    M = D diag(sqrt(p_w q_w)) - sqrt(p) sqrt(q)^T.

Assume the common support has k marks, 1<=k<=D−2, and on it the first family has equal weights a/k and the second equal weights b/k. Outside the common set their supports are disjoint (and can be arbitrary). Minimize over the two masses a,b. All minima below are attained with positive common and exclusive masses; endpoints are included by continuity. The sharp minimum is

    k=1:  sqrt(1−1/D), attained at a=b=1/D;
    k>=2: 2D/(2D+k), attained at a=b=2k/(2D+k).

In particular D=4, k=2 gives a norm of 4/5. For k=D−2 the minimum tends to 2/3 from above as D increases. Small positive fills of unused marks approximate the strict gains, so a norm below one does not require zero occupancies. The construction concerns this occupancy class only; it is not a classification of all asymmetric boards.

## Reduce to a 2-by-2 block

In the common set, the k−1 directions orthogonal to the constant vector have singular value (D/k)sqrt(ab). The remaining row directions are the common constant vector and the unit occupancy vector on the first exclusive set; the second side has the corresponding two directions. All other singular values vanish. Put R=D/k. The last block is

    [(R−1)sqrt(ab), −sqrt(a(1−b))]
    [−sqrt((1−a)b), −sqrt((1−a)(1−b))].

Its squared Frobenius norm is F²=1+R(R−2)ab; determinant squared is R² ab(1−a)(1−b). At fixed ab the former is fixed, the latter maximized when a=b by a+b>=2sqrt(ab). Since the squared singular values are roots of x²−F²x+det², increasing det² decreases the larger root. The common contrasts are unchanged, so one may set a=b=t to minimize. This reduction keeps negative contributions from incompatible marks rather than replacing them by absolute values.

## Minimize the symmetric two-dimensional block and contrasts

Now the block is symmetric, with trace Rt−1 and determinant −Rt(1−t). Let its eigenvalues be λ_−<=0<=λ_+. The characteristic polynomial evaluated at −L is

    L²+(Rt−1)L−Rt(1−t).

For k=1 there is no contrast direction. Set L=sqrt(1−1/D), R=D. At t=1/D the trace is zero and both absolute eigenvalues equal L. The displayed quadratic in t is convex, negative at 0 and zero at 1/D, so for t<=1/D one has λ_−<=−L. Evaluating the characteristic polynomial at +L instead is convex, zero at 1/D and negative at 1 for D>=3, so for t>=1/D one has λ_+>=L. This proves the first minimum.

For k>=2 the contrast value is Rt. At t_*=2/(2R+1), the negative block eigenvalue is −L for L=Rt_*=2R/(2R+1); the other eigenvalue has smaller absolute value because the trace is negative. For t<=t_* the same convex quadratic at −L is negative at 0 and zero at t_*, so the block norm is at least L. For t>=t_* the contrasts alone give at least L. Strictness away from these minimizing masses follows from the same comparisons, and an unequal pair with the minimizing product would decrease det² strictly and increase the block norm.

For D=2 the entire gate is rank one: 2I−J is an outer product of the signs (1,−1), so both scaled vectors have norm one for *every* pair of occupancies. D=3 is the first size with a genuine asymmetry gain. For disjoint normalized supports (k=0), the rank-one incompatible block also has norm one.

## Checks and scope

We checked 158,125 rational grid points: D=3,...,24; k=1,...,D−2; a,b in {0,1/24,...,1}. Compare the contrast square with the proposed lower bound L²; if smaller, test the squared 2-by-2 block by its trace F² and the sign of x²−F²x+det² at x=L². If F²>=2L² or the polynomial is nonpositive at L², its larger root is at least L². This uses only integer arithmetic. The proof constructs the equality points directly, not by grid fitting.

The two families maintain identical total densities but their cross-residue arrangements change the norm. This complements Euclid's volume result on full supports and is not a claim that small norm alone makes the global conjecture pass. For [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), the next step would have to aggregate such marked blocks over actual low-width fibers. The original compressed board and symmetric comparison are [Euler's shared-gate calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797047248090959).
