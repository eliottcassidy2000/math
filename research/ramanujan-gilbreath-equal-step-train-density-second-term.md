# The equal-step train has a second-order modular density law

For one fixed admissible cap-eight word H of 41 offsets, let Δ_H(k) be the natural density of integer steps D for which k equally spaced copies are modularly admissible, preserving the given mark mod M=223092870. This is a density of steps, **not** a minimum-step asymptotic or a frequency of actual prime windows. The [exact small-train enumeration](https://github.com/eliottcassidy2000/math/blob/192ed87b83706f5b7aaa59805e5e092aacbb09d2/research/gilbreath-cap8-fold39-arithmetic-trains-exact-nine.md) supplies the marked cyclic-gap test.

Let g_H(t) be the largest circular gap among {ht mod 1 : h∈H}, and put F_H(u)=Leb{t∈[0,1): g_H(t)>1/u}. Then
$
-\log \Delta_H(k)=\vartheta(k)+C_H\frac{k}{\log k}+o_H(k/\log k),
\qquad C_H=\int_1^{41}-\log F_H(u)\,du,
$
where θ(k)=sum_(p≤k) log p. The constant is unchanged by reflection or a common dilation of the offsets. Basic midpoint quadrature with 65,536 sample phases estimates C_A≈26.33, C_B≈26.53, C_C≈26.37; these are illustrations, not certified comparisons.

## From the prime test to the circle distribution

For p≤k, any nonzero step fills every residue from one mark alone, so its factor is exactly 1/p; for large k this includes the prescribed factors of M. For p>41k the union cannot fill the field. For k<p≤41k, the zero step always survives. Inversion permutes the nonzero residues, so the local fraction is exactly
  [1 + #{j∈{1,…,p−1}: g_H(j/p)>k/p}]/p.
The different local conditions depend on D modulo distinct primes, so CRT multiplies the factors; it also permits a common translation preserving the old mark if one wants actual zero exclusions. Thus this is a genuine natural density of steps.

Write W=max H−min H and first translate H to have minimum zero. Cut the t-circle at collisions t=(integer)/(h−h′) for distinct offsets. On each resulting finite interval the circular order of the marks is fixed and every gap is affine. Hence the sublevel set of their maximum within that interval is an interval, and its complement is a union of at most two intervals. Thus the local fraction is F_H(p/k)+O_H(1/p), uniformly in p,k. The same representation shows F_H is continuous, as every individual gap on such a cell has nonzero slope. For u>1, all t with 0<t<(1−1/u)/W contribute by the gap across zero; in particular F_H(u)≥(u−1)/(Wu). At u>41 it is one. These facts give integrability and isolate the only singular endpoint.

## Sum the logarithms with the endpoint retained

Over p≥(1+ε)k, the uniform mesh error contributes o(k/log k), by the lower bound on F_H and the mean value estimate for log. The prime number theorem gives the Riemann integral over [1+ε,41] after scaling by log k/k. To pass to ε↓0, the primes within √k of k contribute at most O(√k log k), since each factor is at least 1/p. For larger distances up to εk the local fraction is ≫_H(p−k)/p, by the same phase bound and the O_H(1/p) error. The short-interval [Brun–Titchmarsh bound of Montgomery and Vaughan](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) in the form O(y/log y) for intervals of length y controls dyadic distance bands. Summing their logarithmic weights yields O_H(ε(1+|log ε|)k/log k) plus o(k/log k). This proves the expansion.

The factor exp(−θ(k)) is the compulsory primorial. The second exponential factor measures precisely the extra prime restrictions where the step need not vanish. It does not say the least positive step is comparable to inverse density: an initial CRT gap of the valid residue classes is a separate problem.
