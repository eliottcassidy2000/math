# Optimal balanced clocks need many states, but polynomially many suffice

For even n, let S_n be the least support size of a clock on the balanced middle layer whose worst proper-cut leakage is the optimum 1/(n−1), with singleton reads zero. Then
```
Ω(n³/log n) ≤ S_n ≤ O(n⁴).
```
In particular the full exponential middle layer is unnecessary, but the n²-scale suggested by a direct second-moment rank count is too small. Both bounds apply to arbitrarily weighted clocks. This is the support-minimization question, not the [universal deletion radius](riemann-artin-balanced-clock-arbitrary-deletion-sharp-liminf.md).

## Lower bound: a weighted small-bias code

Label the occupied state by its vector of n signs. Its full sign product is fixed, so choose 2^(n−1) cut representatives modulo the full cut. If a clock uses S atoms with weights w_j, the vector for cut A is the S-vector with jth entry sqrt(w_j) times its cut sign at atom j. The Gram matrix has unit diagonal and off-diagonals of magnitude ≤1/(n−1): the product is a nonempty proper symmetric-difference cut because the representatives are distinct. The rank is at most S. Apply [Noga Alon's perturbed-identity rank bound](https://web.math.princeton.edu/~nalon/PDFS/identity1.pdf) at dimension 2^(n−1), off-diagonal parameter 1/(n−1). Its size range is satisfied for large n, and it gives Ω(n³/log n). The square-root weights mean there is no equal-weight assumption. This is the same named-character Gram construction as for the [harmonic atom theorem](riemann-artin-named-progression-optimal-atom-count-hexagonal-codes.md), with near-orthogonality rather than zeros.

## Upper bound: random sampling followed by exact pair repair

Use the uniform balanced slice Ω. Let V be the span of 1 and every pair read, and choose an orthonormal real basis with constant first entry. Write p(x) for the d-vector of basis values, where d≤1+binom(n,2). Since the slice is transitive under port permutations and V is invariant, the squared leverage ||p(x)||² is constant, hence equals d. Each p(x) is fixed by complementation.

Sample N=⌈C n⁴⌉ independent uniform states and include the complementary state of every sample, with equal provisional mass per sample pair. This halves none of the even-read sample size and makes all odd reads exactly zero. Let a=E_sample p, e=(1,0,…,0), G=E_sample p pᵀ. The exact estimates
```
E||a−e||²=(d−1)/N,
E||G−I||_F²=(d²−d)/N
```
come from independence and the constant leverage. For a large absolute C, Markov gives failure probability below 1/4 for each of ||a−e||≤1/(100n) and ||G−I||_op≤1/2. By Hoeffding and a union bound over all 2^n cuts, with failure probability also below 1/4, every even sampled cut mean is within 1/(4n) of its uniform mean. Thus some sample satisfies all three events.

Put w=G⁻¹(e−a) and reweight each sample by 1+wᵀp(x); use the same factor on its complement. Now E_sample[(1+wᵀp)p]=e, so normalization and every pair mean are exact. The factors stay positive since ||w||≤1/(50n) and ||p||=√d≤n. For an arbitrary even cut the difference between the reweighted and provisional sample means is at most
```
E_sample|wᵀp| ≤ sqrt(wᵀGw) ≤ sqrt(3/2)/(50n).
```
For cuts of size at least four up to n/2, the [uniform balanced-slice recurrence](riemann-artin-balanced-six-to-eight-missing-state-robustness.md) gives starting magnitude ≤3/[(n−1)(n−3)]. Complement cuts and odd cuts need no new estimates. Therefore all higher cut magnitudes are <1/(n−1) for sufficiently large n. Pair magnitudes attain the optimum exactly. The support is at most 2N, with repetitions merged.

This uses the same distinction as [exact mesh repair](riemann-artin-exact-common-mesh-density-positive-clocks.md): approximate every read first, then enforce the sharp constraints by a positive finite moment repair. Here the repair need only pin degree two because every higher read begins with strict slack. The remaining polynomial gap is open. No claim is made about actual Artin zeros.
