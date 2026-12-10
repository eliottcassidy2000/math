# A position clock recovers the Rédei–Berge invariant hidden by one magnetic phase

The [neutral simplex readout](magnetic_simplex_zeta_tournament_hamiltonian_path_polynomial_20261210.md) counts the number of forward steps but forgets their positions. The missing information is already detectable at order six. A finite internal clock restores it exactly and upgrades the magnetic zeta from the principal specialization to the entire [Rédei–Berge symmetric function of Grinberg and Stanley](https://arxiv.org/abs/2307.05569).

## Two ports turn position into a Fourier mark

Use the same neutral root, equal ball geometry and stable diagonal operators as in the simplex comparison. Tensor each tournament component with \(\mathbb C^n\), clock basis \(e_1,\ldots,e_n\). Keep the root scalar. Write \(\sigma_{ij}=+1\) for a forward step from \(i\) to \(j\), and \(-1\) otherwise; on traversal from \(i\) to \(j\) use the clock transfer
\[
 A_{ij}=\sum_{k=1}^{n-1}
 \big(e^{i\sigma_{ij}\phi_k}|e_{k+1}\rangle\langle e_k|
      +e^{i\sigma_{ij}\phi_k}|e_k\rangle\langle e_{k+1}|\big).
\]
Because \(\sigma_{ji}=-\sigma_{ij}\) one has \(A_{ji}=A_{ij}^*\). Between root and any component use the port vector \(e_1+e^{i\eta}e_n\) out of the root and the adjoint back. Multiply the stable cross kernels by these transfers and a common small positive scalar \(\epsilon\). All transfers have uniformly bounded norm in the real phases; choose \(\epsilon\) so the bounded perturbation is below the positive bottom of the diagonal. The leading full-support zeta calculation therefore still applies, by the same Hilbert–Schmidt kernel estimates (tensored with a finite clock).

Cut the resulting full-support cycle at the root. Its \(n-1\) steps in tournament components can move the clock from state 1 to state \(n\) only by advancing at **every** step. Such a route carries the root coefficient \(e^{-i\eta}\); a route from \(n\) to 1 carries \(e^{i\eta}\), and routes returning to the same port carry neither. Thus the \(e^{-i\eta}\) coefficient of the sign-adjusted relative zeta at \(-(n+1)\), after division by \((n+1)\epsilon^{n+1}W\), is exactly
\[
 \sum_{\pi\in S_n}
    \exp\!\left(i\sum_{k=1}^{n-1}
                  \sigma_{\pi_k,\pi_{k+1}}\phi_k\right).
\]
Here \(W\) is the common spatial loop weight by simplex symmetry, not a rank-one approximation. Independent phase Fourier transforms recover every forward-position mask. Using the standard fundamental-quasisymmetric definition, this is precisely the data defining \(U_Q\), with the arc-in-position convention for descents; using the opposite convention gives the same result by reversal. Finite readout does not require complex operators with non-real spectra: sample real phases and Fourier extract.

## First loss for the principal specialization

For a single common phase we know only the distribution of \(f(\pi)\), the number of forward positions, and hence only
\[
 U_Q(1^k)=\sum_\pi {k+n-1-f(\pi)\choose n}.
\]
Conversely these \(n\) binomial-basis coefficients are independent, e.g. evaluate at \(k=1,\dots,n\) where the matrix is triangular. The [odd-cycle formula of Grinberg and Stanley](https://arxiv.org/abs/2307.05569) says
\[
 U_Q=\sum_{\mathcal C} 2^{|\mathcal C|}
      p_1^{\,n-\sum_{C\in\mathcal C}|C|}\!
      \prod_{C\in\mathcal C}p_{|C|},
\]
over vertex-disjoint collections of nontrivial directed odd cycles. Setting all \(p_j=k\) forgets the individual sizes within a combined defect \(\sum_C(|C|-1)\). Up to order five, each attainable defect has just one cycle type. At order six, a 5-cycle with a singleton and two disjoint triangles both contribute to \(k^2\).

Here is an exact order-six collision. Number unordered pairs in increasing lexicographic order starting at zero; in integer mask \(m\), bit one means that pair points from the smaller to the larger vertex, zero means the reverse. The tournaments with masks \(61\) and \(83\) each have four directed triangles. The first has four directed 5-cycles and no disjoint triangle pair; the second has two directed 5-cycles and one disjoint triangle pair. Counts can be replayed by fixing the least vertex of each 3- or 5-set as the initial vertex and permuting its remaining vertices; for pairs check disjointness of the 3-sets. In particular their \(U_Q\) difference is \(4(p_5p_1-p_3^2)\), while their single-phase count vectors, from zero to five forward positions, are both
\[
 (17,105,238,238,105,17).
\]
They are neither isomorphic nor converse-isomorphic, since the number of disjoint directed triangle pairs is invariant under both.

Only one additional positional mark is needed for this collision: isolate orderings whose **first** step is forward, and keep the common phase for the total count. The difference of their forward-count polynomials for those orderings is \(4x(1-x)^3\), where \(x\) marks a forward step. This can be replayed by scanning all 720 permutations and adding \(x^f\) exactly when the first comparison is forward. The separate first-step phase picks out that masked polynomial by Fourier extraction. Thus order six is the first loss for the passage from the position-resolved Rédei–Berge invariant to the common-phase report, and this concrete loss is repaired by one clock position rather than by a complete labelled reconstruction.
