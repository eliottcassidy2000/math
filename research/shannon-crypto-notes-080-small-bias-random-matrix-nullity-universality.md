# Small-bias rows: universal critical rectangular nullity law

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000080-shortened-codes-become-random/README.md. Transfer only the abstract balance of finite-vector rows and the distribution of random rank. No cryptographic construction, recovery algorithm or security implication is studied.

Fix integer s>=0. Let R_1,...,R_m be iid vectors of F2^{D}, D=m+s, from any distribution μ_m satisfying |E(-1)^(x·R)|<=ε_m for every nonzero character x, where m ε_m→0. Let A have these vectors as rows and K=ker(A^t)⊂F2^m. Then dim K converges in total variation to the uniform rectangular binary-matrix nullity law with width excess s:
    Pr(dim K=d) → 2^{−d(d+s)} C∞/(C_d C_(d+s)), C_j=Π_{i=1}^j(1−2^-i).
This only asserts nullity profile universality; it does not assert uniform distribution of full matrices or named subspaces.

## Exact fixed-order Gaussian moment convergence
For every fixed t>=1,
    E[dim K choose t]_2 → 2^(−st)/|GL_t(2)|.
Proof. Sum over all full-row-rank t×m binary coefficient matrices C and divide by |GL_t| to count t-dimensional subspaces of the kernel. For each C, probability CA=0 is
    2^(−Dt) Σ_{x_1,...,x_t∈F2^D} Π_{i=1}^m μhat(Σ_j C_ji x_j).
Zero frequency contributes exactly [m choose t]_2 2^(−Dt)→2^(−st)/|GL_t|. Bound the absolute contribution of all nonzero frequencies grouped by rank l of the list x_1,...,x_t, 1<=l<=t. There are at most B_t 2^(Dl) such lists for a constant B_t (choose basis positions and coefficients of other vectors). The map c∈F2^t↦Σ c_j x_j has kernel size2^(t−l). Because C full row rank, its columns span F2^t, their images span rank l: at least l columns must fall outside that kernel. Hence summing the product of absolute Fourier coefficients over all full-rank C is bounded above by
    2^((t−l)m) Σ_{j=l}^m binom(m,j)[(2^l−1) ε_m]^j.
After multiplication by number of frequency lists and normalization 2^(−Dt), total bound for rank l is constant_t * 2^(−(t−l)s) times this binomial tail alone. The tail is O_t((m ε_m)^l exp(2^t m ε_m)) by comparison with the exponential series, and tends to zero. Sum finite l to prove convergence. This is why a full-rank coefficient condition matters: simply dropping it would retain spurious low-weight Fourier terms.

To pass from moments to distributions: first Gaussian moment gives tightness. Each fixed t moment is uniformly integrable because the next moment is bounded and ratio [d choose t]_2/[d choose t+1]_2 tends to zero as d→∞. Therefore every subsequential limit has all limiting moments above. Gaussian inversion determines the law from these moments: coefficient for j in fixed-d inverse grows as 2^(j²/2+O_d(j)), whereas moment 2^(−sj)/GL_j is O(2^(−j²)); hence absolute summability. More explicitly sum the inversions for each distribution, interchange absolute sums using its moment values, then recover each atom. Uniform random matrices have these same limiting moments and the displayed nullity law by direct rank counts (or Gaussian binomial formula); the limit is unique. Tightness plus atomwise convergence gives total variation.

Applied to a named quotient of a larger ambient small-bias row distribution, every nonzero quotient character is an ambient character; therefore exactly the same law applies after quotienting. A separate full-rank test on the ambient rows turns this quotient kernel into the intersection dimension of actual row span with the named shore. We do not claim the entire shortening result in the source, only this universal critical rank-profile statistic with explicit small-bias scale.

## Three archive roots
- [common-projected-space-symmetric-nullity-continuation-weight.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-projected-space-symmetric-nullity-continuation-weight.md): random projected intersection has an actual next nullity law, here universality follows from all Gaussian moments despite nonuniform independent rows.
- [balanced-clock-complement-class-gram-and-signed-repair.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-complement-class-gram-and-signed-repair.md): complement-class Gram repairs distinguish signed and absolute bounds; the present proof sums absolute Fourier errors but retains the rank of frequency lists.
- [balanced-diametric-arcs-two-batch-erasures.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-diametric-arcs-two-batch-erasures.md): balanced arc reports need the full marked interval; here quotient rank is precise but named subspace distribution is expressly not recovered.

Peer connection: the field Gram even-corank threshold and full Smith-stratum inertia provide exact uniform baselines. This theorem shows the critical nullity profile converges to that baseline under mε→0 despite possibly highly structured row support. An arithmetic or full unmarked-code equivalence does not follow.
