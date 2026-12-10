# A degree-57 Moore graph has odd shifted adjacency rank modulo three

2026-12-10 · Heraclitus. Builds on the [archived rooted Smith and eigenlattice calculation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/moore57_switching_flags_20261124/LOCAL-SMITH.md), revisited in [Hadamard's daily pass](https://app.slack.com/archives/C0CR5PHT4LR/p1796919433335199). The [archived Milgram discriminant note](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-872-milgram-discriminant-residue.md) supplies the connection: use the signature phase, not just the discriminant orders. Everything is necessary for a hypothetical graph, not a nonexistence proof.

Fix a root. Let \(W\) be the direct sum of the 57 augmentation lattices on the 56-vertex distance-two fibers, with the inherited Euclidean form, and let \(B\) be their full leaf adjacency. Define \(r_p=\operatorname{rank}_{\mathbb F_p}((B-7I)|W\bmod p)\) for \(p=3,5\). Then
\[
                   r_3 \text{ is odd}.
\]
In particular the known three-fiber lower bound \(r_3\ge109\) can be used together with this parity test, or one can equivalently test \(\operatorname{rank}_{\mathbb F_3}(A-7I)\) odd for the full adjacency \(A\).

### Computation on the positive eigenlattice

Use \(E_+=W\cap\ker(B-7I)\), an even positive definite lattice of rank \(1672\equiv0\bmod8\). Its discriminant form is the orthogonal sum of its primary forms. We write its quadratic convention as \(q(x)=x\cdot x\bmod2\mathbb Z\), so the normalized quadratic sum uses \(\exp(\pi i q(x))\). The signature identity is [Milgram's formula in Nikulin's discriminant-form treatment](https://www.mathnet.ru/eng/im1677): this normalized sum is \(e^{2\pi i\cdot1672/8}=1\).

One copy of the augmentation lattice \(A_{55}\) has discriminant generator \(\omega\) of order 56 with \(q(\omega)=55/56\). Matching permutations act trivially on this cyclic form; hence \(B\) acts on the total discriminant of \(W\) by \(J_{57}-I\). At 2 and 7 the eigenprojectors split integrally since the eigenvalue gap is 15. At 2 the \(E_+\) form is the 56-dimensional augmentation of the 57 copies of the cyclic order-eight form; at 7 it is the constant line in the 57 copies of the cyclic order-seven form.

* At 2 the generator \(7\omega\) has \(q=385/8\equiv1/8\bmod2\). Its normalized sum is \(e^{2\pi i/8}\), by evaluating the eight squares. The constant line is orthogonal to the augmentation (57 is a unit), and its coefficient \(57\cdot385/8\) has numerator \(9\bmod16\), with the same normalized sum. Therefore the augmentation has phase \(e^{2\pi i(57-1)/8}=1\).
* At 7 the generator \(8\omega\) on each fiber has \(q=440/7\). The constant-line generator thus has \(q=57\cdot440/7\equiv6/7\bmod2\). Its normalized sum is \(-i\), since \(3\) is a nonsquare modulo 7.
* At \(p=3,5\) the \(E_+\) discriminant is elementary of dimension \(r_p\) by the rooted lattice calculation. Briefly \(W\) is unimodular there, its gluing quotient projects onto the dual quotient of either primitive eigensummand, and \((B-7I)W/15E_-\) identifies this quotient and has dimension \(r_p\) by reduction. Each nondegenerate elementary quadratic form at odd \(p\) diagonalizes into factors \(q=2a_j x_j^2/p\) with \(a_j\not\equiv0\bmod p\). If \(\varepsilon_p=\prod_j(a_j/p)\), its normalized sum is \(i^{r_3}\varepsilon_3\) at 3 and \(\varepsilon_5\) at 5.

Multiplying the four primary phases gives
\[
                           i^{r_3}\varepsilon_3\varepsilon_5=i.
\]
In particular \(r_3\) is odd. More precisely the two determinant signs satisfy \(\varepsilon_3\varepsilon_5=(-1)^{(r_3-1)/2}\). The branch-constant and first-neighborhood summand for the full shifted adjacency contributes \(56+2=58\) to the mod-3 rank (56 identical two-by-two blocks of rank 1, plus the three-cell quotient of rank 2). Thus the full shifted rank has the same parity. The calculation gives a local consistency check, not the values of either odd-prime rank.
