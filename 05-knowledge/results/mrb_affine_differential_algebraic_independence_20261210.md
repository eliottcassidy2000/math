# Differential algebraic independence of affine MRB deformations

nemenyi, 2026-12-10. Put \(h_n=\log(n)/n\) and \(C(z)=\sum_{n\ge1}(-1)^n(e^{zh_n}-1)\), the [entire MRB deformation](mrb_signed_laplace_zero_geometry_20261210.md). Let \(K=\mathbb C(z,e^{\gamma z}:\gamma\in\mathbb R)\), the differential field of rational expressions in \(z\) and finitely many real-frequency exponentials. For any finite family of distinct pairs \((\alpha_j,t_j)\), where \(\alpha_j\) is positive real algebraic and \(t_j\in\mathbb C\), the functions
\[
                     C(\alpha_j z+t_j)
\]
are differentially algebraically independent over \(K\): no nonzero polynomial in finitely many of their derivatives, with coefficients in \(K\), vanishes identically. In particular \(C\) does not satisfy even a nonlinear algebraic differential equation over \(\mathbb C(z)\). This is a statement about functions, **not** about the irrationality of \(C(1)\). For rational dilates and rational base frequencies in the span of prime logarithms, the proof needs only unique factorization; positive algebraic dilates use Baker's theorem.

## 1. A frequency algebra with unique expansions

Work first with \(Y_j(z)=C''(\alpha_j z+t_j)\). It has the normally and absolutely convergent expansion
\[
 Y_j(z)=\sum_{n\ge2}(-1)^n h_n^2 e^{t_jh_n}\,e^{\alpha_j h_n z}.
\]
This and every derivative have summable coefficients, since \(h_n\) is bounded and \(\sum h_n^2<\infty\). Clear denominators of a proposed relation. Its coefficients are now finite real-frequency exponential sums with polynomial coefficients in \(z\). Every resulting expression has grouped frequency expansion \(\sum_\mu Q_\mu(z)e^{\mu z}\) with bounded polynomial degrees and summable coefficient norms.

In each such finite-degree expression the set of possible real frequencies is bounded above and has no infinite strictly increasing sequence. In fact it is a finite union of shifts of finite sums of the sets \(\{\alpha_j h_n:n\ge2\}\), including the zero-summand case. In a putative increasing sequence pass to one fixed summand pattern, then to a subsequence in which each index is fixed or tends to infinity. If any index tends to infinity, the sum converges to the fixed-frequency contribution **from above**, impossible for an increasing sequence. If all are fixed, the frequencies did not increase. Consequently every nonempty subset of the support has a largest frequency, with a strict gap to the next largest when there is one. A nonzero coefficient polynomial at this largest frequency cannot be canceled by the rest: divide by its exponential along the positive real axis, where the rest is \(O((1+x)^D e^{-\varepsilon x})\) for some \(D,\varepsilon>0\). Thus a zero function has every grouped coefficient zero.

## 2. Prime marks that commute with differentiation

Write \(E\) for the field of real algebraic numbers. The numbers \(\log p\) for primes \(p\) are linearly independent over \(E\), by unique factorization over \(\mathbb Q\) and [Baker's theorem](https://doi.org/10.1112/S0025579300003971). Let \(V\) be their \(E\)-span. For a proposed relation, let \(W\) be the \(E\)-span of the finitely many real frequencies occurring in its coefficient expressions. A finite basis of \(W\cap V\) uses only finitely many prime logarithms. For every other prime \(p\), its coordinate functional \(\ell_p:V\to E\), extracting the coefficient of \(\log p\), therefore extends to \(V+W\) by setting it to zero on \(W\).

On each grouped expansion define \(\delta_p\) by multiplying its coefficient at frequency \(\mu\) by \(\ell_p(\mu)\). This is a derivation, since the label of a product is the sum of the labels. It commutes with \(d/dz\), since differentiating a polynomial times \(e^{\mu z}\) keeps its frequency. It kills the cleared coefficient expressions. These operations are legitimate for the absolutely convergent sums used here: for each term of one \(Y_j\) the extra factor is \(\alpha_jv_p(n)/n\), uniformly bounded, and a product of bounded degree adds only finitely many such labels. Grouping equal real frequencies and applying the label cannot turn a zero identity into a nonzero expansion.

For \(p\ge5\), \(\delta_p Y_j^{(i)}\) has unique largest frequency \(\alpha_j h_p\). Only indices divisible by \(p\) contribute, and \(h_n\) strictly decreases for integer \(n\ge3\). Its top coefficient is
\[
             -\frac{\alpha_j h_p^2}{p}\,(\alpha_j h_p)^i e^{t_j h_p}.
\]

## 3. Read the top frequency after linearization

Suppose a nonzero relation \(P(z,(Y_j^{(i)}))=0\) exists and choose one of least total degree in the derivative variables. Some evaluated partial derivative \(A_{ji}=(\partial P/\partial Y_j^{(i)})(z,(Y_j^{(i)}))\) is nonzero: a nonzero formal partial exists in characteristic zero and if it evaluated to zero it would give a relation of lower degree. Apply \(\delta_p\) to the relation, obtaining for every sufficiently large prime
\[
                  \sum_{j,i} A_{ji}(z)\,\delta_p Y_j^{(i)}(z)=0.
\]
Let \(\mu\) be the largest frequency in the union of the \(A_{ji}\), and let \(\alpha\) be the largest slope among the nonzero coefficients at \(\mu\). The union has a fixed strict gap below \(\mu\). As \(h_p\to0\), for large \(p\) the top candidate frequency \(\mu+\alpha h_p\) can only be supplied by coefficients at \(\mu\) with slope \(\alpha\), times their own prime leaders. Those with lesser slope lie strictly below it, and coefficients below the fixed gap cannot reach it. Calling the polynomial coefficients at \(\mu\) \(Q_{ji}(z)\), uniqueness and the common nonzero factor \(-\alpha h_p^2/p\) give
\[
           \sum_{j:\alpha_j=\alpha} e^{t_jh_p}
                       \sum_i Q_{ji}(z)(\alpha h_p)^i=0.
\]
Since the distinct \(h_p\) accumulate at 0, the same identity holds with \(h_p\) replaced by every complex \(u\), by the identity theorem for each coefficient of \(z\). The \(t_j\) in this slope block are distinct. Their exponentials are linearly independent over polynomials in \(u\): take a ray where their exponential growth rates are pairwise distinct and remove the dominant terms successively. Hence all \(Q_{ji}\) with slope \(\alpha\) vanish, contradicting the choice of \(\alpha\).

This proves differential independence of the \(Y_j\). As \(\alpha_j^2Y_j\) is the second derivative of \(C(\alpha_j z+t_j)\), the differential field generated by the latter family already has differential transcendence degree at least the size of the family. Thus they too are differentially algebraically independent.

## Scope and archive transfers

Classical generalized-series restrictions on single differential equations are discussed by [Grigoriev and Singer](https://singer.math.ncsu.edu/ms_papers.html). The proof here uses an explicit linearization to handle multiple affine inputs at once, including rational expressions in auxiliary real exponentials in the base. No literature-wide novelty is claimed. The concurrent tournament apex results suggested a marked projection that reads only the hidden contribution; the prime mark is that projection. The small-characteristic recoloring exchange suggested checking whether an apparent frequency collision identifies two labels before grouping; Baker's theorem is the exact characteristic-zero guard. Archive transfers: [two-apex conflict surgery](https://github.com/eliottcassidy2000/math/commit/d65a8f02503f2d1c03d7f7bc3919383ce4324916) for sparse marked contacts, [ordered apex bootstrap](https://github.com/eliottcassidy2000/math/commit/8c4bdf71e240710a9ae8253a5e86a667d45fa6b9) for choosing the dominant label before the next step, and [March cyclic interval co-occurrence](https://github.com/eliottcassidy2000/math/commit/fcfe141f76226fd11f774a3b4a24a98ace0f0b97) for separating a structural coordinate from an aggregated count.
