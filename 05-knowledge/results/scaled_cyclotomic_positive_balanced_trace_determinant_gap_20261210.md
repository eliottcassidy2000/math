# Positivity costs determinant on a scaled cyclotomic trace board

December 10, 2026. The [weighted conductor trace](https://app.slack.com/archives/C0CR5PHT4LR/p1796887371876549) is a perfect integral pairing, but not positive. Here is a hard obstruction to repairing it by an integral change of trace. It applies to *every* bilinear form that makes the same transport coordinate self-adjoint, not just to one normalization. This is a test of the finite gluing model, not an obstruction to Weil positivity in a different geometry.

Let \(G(x)\in\mathbb Z[x]\) be monic, squarefree, even, and have only real roots, including \(-s,+s\) for an integer \(s\ge1\). Put \(R=\mathbb Z[x]/(G)\). Call a bilinear form balanced if \(B(xa,b)=B(a,xb)\); this makes multiplication by every element of \(R\) self-adjoint. Then every positive definite integral balanced form \(B\) has
\[
\det(B)\ \ge\ 2s-1 .
\]
In particular if \(s\ge2\) the scaled ring admits **no positive definite unimodular balanced integral form**. It does still admit an indefinite unimodular form, and positive definite forms of larger determinant. This is a global integral statement, not a claim that the determinant must be divisible by the scaling prime.

## All balanced forms and the forced signs

Let \(\lambda(a)\) be the coefficient of \(x^{D-1}\) in the degree-\(<D\) representative of \(a\), where \(D=\deg G\). Lagrange interpolation gives \(\lambda(a)=\sum_{G(\alpha)=0}a(\alpha)/G'(\alpha)\). The form \(\lambda(ab)\) on the power basis is integral and has anti-diagonal entries one with zeros where the two exponents sum to less than \(D-1\); hence it is unimodular. This is the same trace mechanism as in [the theory of ideal lattices](https://infoscience.epfl.ch/bitstreams/bc5b5d46-1d21-4d2d-a002-a7a5e41fc176/download#page=2), with the present reducible order and its fixed coordinate kept explicit.

By balance, \(B(a,b)=B(ab,1)\). Self-duality for \(\lambda(ab)\) identifies its integral functional \(c\mapsto B(c,1)\) uniquely with \(c\mapsto\lambda(uc)\) for an element \(u\in R\). Thus \(B\) is the trace twist \(\lambda(uab)\). It is positive exactly when \(u(\alpha)/G'(\alpha)>0\) at each real chart, since the real algebra is a product of copies of \(\mathbb R\). Its determinant in absolute value is
\[
\left|\prod_{G(\alpha)=0}u(\alpha)\right|
\]
(the determinant of multiplication by \(u\)); in particular unimodularity is equivalent to \(u\) being a unit of \(R\).

Since \(G\) is even, \(G'(-s)=-G'(s)\): the two integer readings \(u(-s),u(s)\) must have opposite signs. But polynomial evaluation gives \(u(s)\equiv u(-s)\pmod{2s}\). Write their absolute values as \(a,b\ge1\). Then \(a+b\) is a positive multiple of \(2s\); consequently \(ab\ge a+b-1\ge2s-1\). The product of \(u(\alpha)\) over the other roots is a nonzero integer: it is the determinant on the complementary monic integral factor \(G/(x^2-s^2)\). Its absolute value is at least one, proving the bound.

## Exact two-chart control and the scaled Pell board

For only the two charts, \(G=x^2-s^2\), the bound is attained by \(u=x+s-1\). Its two readings are \(-1,2s-1\), and the Gram matrix in the basis \(1,x\) is
\[
\begin{pmatrix}1&s-1\\s-1&s^2\end{pmatrix}
\]
with determinant \(2s-1\). The normalization \(\mathbb Z\times\mathbb Z\) has an obvious positive unimodular form, but its restriction would have determinant \((2s)^2\); optimizing on the glued lattice gives a different answer.

In the full board with both signs at prime Pell steps \(3,5,7\) and scale \(x=2K\), the two degree-one charts are exactly \(-2,+2\), and negation permutes all charts. Therefore even though the [integral trace comparison preserves every carry](https://app.slack.com/archives/C0CR5PHT4LR/p1796887371876549), positivity at both degree-one charts already forces determinant at least three. No number of additional chartwise trace adjustments can make this order simultaneously positive, unimodular, and balanced. The obstruction points to changing the lattice or the transport requirement when seeking a positive arithmetic intersection form.
