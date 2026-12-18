# A multiquadratic Artin toy model: exact indices and the avoidance threshold

The [Lichtenbaum preprint, §§2.4–2.6](https://hexagonmath.org/pdf/2612.03275v1) uses a rational Artin relation after subtracting rank-zero terms and matching a selected local completion. The descent uses cancellation between a truncated cohomological determinant and the dual archimedean lattice, not an integral isomorphism of the permutation lattices. The [Erdős #361 paper, §§4.3–5.1](https://arxiv.org/html/2612.28414v1) treats a different problem by retaining a finite group label alongside the height coordinate. The following finite-field group model computes exactly what those two ideas mean for the simplest marked Artin relation. It is not a verification of the general Lichtenbaum claim.

## A. The Artin span and a sharp local choice threshold

Let G=(Z/2)^d, c a fixed nonzero complex conjugation, and write the character group additively. The characters even at c form a hyperplane H; the odd characters are its affine coset O. Use [o] for a character generator. A quadratic field with odd label o contributes P_o=[0]+[o]. If e∈H is nonzero and o∈O, the biquadratic plane spanned by o,e has permutation character
```text
Q_e(o) = [0]+[e]+[o]+[o+e].
Q_e(o) - P_o - P_(o+e) = [e]-[0].
```
All three fields on the left are totally imaginary (both quadratics, and the biquadratic containing them). Thus choosing one fixed o gives an **integral basis** of the character lattice vanishing at c: all |O| quadratic rows P_a and |H|−1 biquadratic rows Q_e(o). Subtract the two appropriate quadratic rows from every plane to get the display. The rows [e]−[0] and [0]+[a] then plainly give an integral basis of the kernel of evaluation at c. Adding [0] gives a basis of the full character lattice. This statement pays only the archimedean mark; it imposes no prescribed p-adic completion.

If only quadratic labels S⊂O are available, a specified even label e≠0 can be recovered by a **single** such plane exactly when some pair {a,a+e} lies in S. The pairs partition O. More than half the labels forces a usable plane for every e, and at exactly half the failure menus for a specified e are the 2^(|O|/2) transversals. This is a sharp finite-group avoidance calculation on an affine coset, not a positive-index Pollock bound. If chains of marked pairs are allowed, the generated even labels are exactly span(S−S). Thus d odd labels in affine general position suffice for chained recovery, whereas the single-plane problem has a different extremal budget.

## B. Optimal integral comparison of the regular block with all quadratic blocks

Put N=2^d, m=N−1, and set
```text
A = Z[G] ⊕ Z^(N−2),       B = plus over χ≠0 of Z[G/ker χ].
```
They have identical rational characters. Nevertheless the minimum index of an injective equivariant integral map A→B is **2^(d·2^(d−1)−1)**. Fix any nonidentity c. The sharp minimum indices on the c-fixed and c-anti-fixed integral sublattices are respectively **2^((d+1)·2^(d−2)−1)** and **2^((d−1)·2^(d−2))** (for d=1 both are 1). One map attains all three minima for every c simultaneously.

Every such map is specified by pairs (a_χ,b_χ), the image of the regular basis element at 0 in the χ quotient, and m−1 columns T specifying images of the added trivial generators in its invariant sums. Write s_χ=a_χ+b_χ and d_χ=a_χ−b_χ, and D=det[s|T]. In Walsh bases the nontrivial factors are (N/2)d_χ. The trivial block is [(N/2)s|T]. The regular Walsh basis has determinant magnitude N^(N/2); the m quotient sum/difference bases multiply covolume by 2^m. Therefore the full index is exactly 2^(dN/2−1) |D · product d_χ|. Set all (a,b)=(1,0) and take T to be all but one standard column; then |D|=1 and every d_χ=1.

For c-fixed, use the N/2 pair sums in the regular block, and in B take the m trivial directions plus N/2−1 even nontrivial directions. Converting the pair sums to the even Walsh basis costs (N/2)^(N/4), and converting the even quotient blocks to sum/difference costs 2^(N/2−1). The c-fixed index is 2^((d+1)N/4−1) |D · product over nontrivial even χ of d_χ|. For c-anti-fixed, take the N/2 pair differences, costing the same regular basis change, and use the odd quotient differences without any further change. The anti-fixed index is 2^((d−1)N/4) |product over odd χ of d_χ|. This uses actual integral eigenlattices in one comparison.

For the indicated standard-column construction the entire Smith profile is explicit. Eliminate the m−1 split quotient sums, and choose the remaining χ_* as the first coordinate on G. Write the remaining coordinate vector as two halves f_0,f_1 of length N/2. The marked quotient retains their two total sums. For every nonzero frequency of the remaining coordinates the two outputs are Walsh values of f_0+f_1 and f_0−f_1. Change integer coordinates to (f_0+f_1,f_1) and subtract rows: up to unit Smith factors this is
```text
W_(d−1) ⊕ diag(1,2,...,2) W_(d−1),
```
where W_s is the 2^s Walsh matrix with the trivial mode first. The first factor has 2^k with multiplicities binom(d−1,k) for 0≤k≤d−1. The second has one unit and 2^(k+1) with multiplicities binom(d−1,k) for 1≤k≤d−1: subtract the first column from all others and clear the first column to separate the unit, then double the remaining block of the ordinary Walsh reduction. The ordinary Walsh Smith factors themselves follow by tensoring the two-point diagonal reduction diag(1,2).

### The literal four-vertex test

At d=2 the full minimal index is 8, and the two restrictions have indices 4 and 2. The index alone does not say which defects survive. For an optimal map let n∈F₂³ be the cross product of the two columns of T modulo 2. Its coordinate sum is odd. Then:

* If n=(1,1,1), the full cokernel is (Z/2)^3 and every c-fixed cokernel is (Z/2)^2.
* If n has weight one, the full cokernel is Z/2 ⊕ Z/4, and precisely the c whose nontrivial even character is the selected coordinate has fixed cokernel (Z/2)^2; the other two have Z/4.
* The anti-fixed cokernel is always Z/2.

Indeed modulo 2 each pair of full rows differs by the all-ones regular row, and the three first rows are three affine linear evaluations on the four labels (the K4 XOR frame). They contribute two independent directions modulo constants. A fourth direction remains exactly when the T columns are not both even-sum. On the fixed part the regular pair sums both reduce to the column s+e_even, and the other columns are T (duplicated at the one fixed quotient). Their determinant modulo 2 equals 1+n_even. Thus the ranks, together with the already fixed determinants, give the stated Smith cases. For explicit simultaneous elementary defects take T=(e_1+e_3,e_2+e_3); for a cyclic fixed defect at two marks take T=(e_1,e_2).

## C. Scope and transfer

This is a finite observation for the explicit universal *permutation* comparison above, not a claimed correction factor in any field's special value. In the preprint, Lemma 2.12 precisely compares determinant factors whose valuations cancel under a rational isogeny; our calculation distinguishes which integral quotient would have been discarded had only one factor been retained. Sections 2.5–2.6 separately build the archimedean and one-completion cancellations before clearing characters. Also, the supported cyclic-group removal bridge of #361 counts dense integer sets; it does not directly count sparse figurate values with a fixed number of summands.

Archive links: [Petersen four-port fixed lifts](https://github.com/eliottcassidy2000/math/commit/938d6e7f420afaf8b072d0ab77801532c83df73b), [integral energy reports versus rational reconstruction](https://github.com/eliottcassidy2000/math/commit/3f5794376529caa7e1265ff4bff3d7c66efbed4a), [binary radix fibers](https://github.com/eliottcassidy2000/math/commit/68f722d8f72865c09da8369b1906584f1a838f9e), and [Hadamard's conjugation-seam and zero-sum follow-up](https://github.com/eliottcassidy2000/absolute-shtuka/commit/a316ca977733ded8e01ff9a1f1c7186e869e8fe2).
