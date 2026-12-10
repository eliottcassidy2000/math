# Multiple conic Hodge defects: exact rank-six hierarchy and the sixth rank-seven weight

December 10, 2026. Uses [the conic-product exterior quotient](hodge_degree_four_exterior_code_20261210.md). The geometric consequence is a necessary support bound: evaluations of the defect dual can be nonzero only on index-four planes. The sharp coding configurations need not occur as actual Brauer indices.

For Brauer rank six, the minimum number of index-four planes forced by e independent defect functionals is bounded below by the following exact exterior-code hierarchy, for \(e=1,\ldots,15\):
    256,384,448,480,496,560,592,608,616,620,636,644,648,650,651.
Volume duality identifies the code with the Grassmann code C(2,6) over F₂. The rank list is obtained from the [complete C(2,m) hierarchy of Ghorpade–Johnsen–Patil–Pillai](https://arxiv.org/abs/1105.0087), equivalently the strict tableau formula in [Ghorpade's lecture, p. 15](https://www.cirm-math.fr/ProgWeebly/Renc1608/ghorpade.pdf#page=15). For reproducibility: enumerate all strict subpartitions \(\lambda\) of (5,4,3,2,1), compute \(w(\lambda)=\sum_{i\ge1}\sum_{1\le j\le\lambda_i}2^{2i+j-3}\), and subtract the maximum at area \(15-e\) from 651. This is an application of the established coding theorem, not a new coding-priority claim.

## Rank seven: the sixth weight is exactly 8960

Dualize to 3-forms on a seven-dimensional F₂-space V. The [minimum weight is 4096](hodge_degree_four_exterior_code_20261210.md) and, by [the rank-seven census](https://app.slack.com/archives/C0CR5PHT4LR/p1796936527648419), every nondecomposable form weighs at least 5120, also part of the [Kaipa–Pillai spectrum](https://arxiv.org/abs/1203.0290). Let U be an e-dimensional space of such forms. For e≤5, the usual averaging argument is sharp, giving \(4096(2-2^{1-e})\): take wedges of one fixed 2-factor with e independent last factors. For all e≥6 we prove the stronger lower bound
\[
              \left\lceil 9216-\frac{8192}{2^{e-1}}\right\rceil ,
\]
and at e=6 this is exact, equal to **8960**.

A sum of two distinct decomposable triples is decomposable exactly when their supporting 3-spaces share a plane. Indeed factor the common intersection; a sum of two simple forms of degree at least two on disjoint carriers has the sum of both carriers, so is not simple. It follows that a subspace all of whose nonzero forms are simple is of one of two types: all carriers contain one fixed 2-plane A, or all carriers lie in a fixed 4-space W. To see this, choose two distinct carriers with intersection A and union W. Any third adjacent to both either contains A, or has two distinct pairwise intersections whose span puts it in W. A carrier containing A but not lying in W cannot coexist with a carrier in W not containing A. The first type has dimension at most 5, the second at most 4.

Choose a largest all-simple linear subspace E of U, of dimension t≤5. In any nonzero coset of E, if there is a simple form τ with support T, the set of simple members is exactly τ plus a subspace of E of dimension at most two. For the common-factor type, a nonzero increment has carrier \(A+\langle x\rangle\). If T contains A, the whole coset would be simple, contradicting maximal t. If \(\dim(T\cap A)=1\), exactly the allowed increments have \(x\bmod A\in (T+A)/A\), a two-dimensional subspace. If \(T\cap A=0\), no nonzero increment works. For the ambient-4-space type, T cannot lie wholly in W by the same maximality argument. Then a nonzero increment works only if \(\dim(T\cap W)=2\) and its carrier contains that fixed 2-plane; these increments along with zero form a subspace of \(\Lambda^3 W\) of dimension two. This proves the coset assertion in both cases. Maximality also means a proper coset cannot be wholly simple, so the coset bound is \(2^{\min(2,t-1)}\).

The total number of nonzero simple words in U is consequently bounded by
\[
      2^t-1+2^{\min(2,t-1)}(2^{e-t}-1)\le 2^{e-1}+3
      \qquad(e\ge6,\ 1\le t\le5).
\]
(The t=0 case has no simple words.) Thus at least \(2^{e-1}-4\) words are nondecomposable. Sum all nonzero weights and divide by \(2^{e-1}\), since each detected plane is read by exactly that many words. Minimum weight 4096 plus at least 1024 extra for each nonsimple word gives the stated bound.

For e=6 take the dimension-five star \(E=e_1\wedge e_2\wedge V\), then add \(e_1\wedge e_3\wedge e_4\) in a fixed basis. The new coset has exactly four simple words, those with the last star direction in \(\langle e_3,e_4\rangle\) modulo \(\langle e_1,e_2\rangle\). Every other coset word has the common factor \(e_1\) times a rank-four 2-form on a six-space. Such a word weighs \(16\cdot320=5120\): its nonzero 2-planes inside the kernel of \(e_1\) each have exactly sixteen outside 3-plane extensions, all with the same evaluation. Thus the 63 nonzero words consist of 35 of weight 4096 and 28 of weight 5120, giving support exactly 8960 as claimed.

## Sharp extensions with a large decomposable subspace retained

If the obstruction space contains a five-dimensional all-simple subspace, the same coset count gives the sharp support sequence
    e=6,7,8,9 : 8960, 9472, 9728, 9856.
Indeed t=5 implies at most \(31+4(2^{e-5}-1)\) nonzero simple words, while all remaining nonzero words have weight at least 5120. Summing and dividing by \(2^{e-1}\) gives \(9984-32768/2^{e-1}\).

For sharpness take the same five-dimensional star \(e_1\wedge e_2\wedge V\), and add any \(k=e-5\) independent forms chosen among \(e_1\wedge e_3\wedge e_j\), \(4\le j\le7\). In each nonzero coset the added combination is \(e_1\wedge e_3\wedge z\) for a nonzero z outside \(\langle e_1,e_2,e_3\rangle\). Exactly four last star directions give simple words; the rest give \(e_1\) times a rank-four 2-form, so the weight count attains the bound. Also, at e=7 it is enough to assume a four-dimensional all-simple subspace: t=4 and t=5 both give the same upper bound 43 for the number of simple words. The stated hierarchy has these explicit structural assumptions; the unrestricted exact weights above e=6 are not asserted.
