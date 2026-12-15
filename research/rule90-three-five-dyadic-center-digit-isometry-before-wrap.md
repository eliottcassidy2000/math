# Mixed odd-center masks retain every named 2-adic digit before cyclic wrap

Write the scale-\(j\) factor as
\[
L_j(C_j)=C_j+X^{2^j}+X^{-2^j},
\quad
T(C)=\prod_{j=0}^{m-1}L_j(C_j),\quad C_j\in\mathbf Z.
\]
This is the weighted dyadic stencil used in the [mixed-center ternary seam](https://github.com/eliottcassidy2000/math/blob/f7665fbd514d250b87c7f5c38691ae2b52fe50b4/research/rule90-mixed-center-ternary-unit-sign-restores-smith.md). Over the infinite lattice the full marked row is *exactly isometric* to its center-weight list for the coefficientwise 2-adic metric:
\[
\min_e v_2\big([X^e](T(C')-T(C))\big)
=\min_j v_2(C'_j-C_j).
\]
This holds for arbitrary integral centers and, by the same argument, every residue prime. In particular weights \(3\) and \(5\) have identical Boolean stencils, but **no nontrivial pattern of \(3\leftrightarrow5\) switches disappears at the next digit** before wrap. Multiple switches are not only detectable; the full row records which stages changed.

Proof. If the right side is \(k\ge1\), divide the telescoped product difference by \(2^k\) and reduce mod two. It is the sum of \(\prod_{\ell\ne j}L_\ell(C_\ell)\) over the indices that differ first at digit \(k\). All those Laurent polynomials have leading coefficient one, at different highest exponents \(M-2^j\) where \(M=2^m-1\). Their sum is nonzero by the largest surviving exponent. These same pivots recover the bit vector by triangular elimination. If \(k=0\), use the exact telescoping expansion with mixed old/new factors: the same distinct extremal exponents and unit leading coefficients still prove the statement (linear decoding at digit zero is replaced by recovering the first varying center and then continuing). A cyclic clock of length greater than \(2M\) still preserves every coefficient of this supported row; at smaller lengths wrap can superpose the marked pivots and needs a separate test.

Contrast repeated use of the **same** spatial scale: for \(F(X)=3+X+X^{-1}\) and \(F+2\), the first differing coefficient digit of \((F+2)^t-F^t\) is \(1+v_2(t)\). Each binomial term is divisible by that power, since \(v_2(\binom{t}{i})\ge v_2(t)-v_2(i)\); the coefficient at the extremal remaining exponent \(t-1\) is exactly \(2t\). Thus a repeated center can hide one more digit when the time doubles, but a new spatial scale preserves a separate named comparison. This differentiates two meanings of overlapping Sierpiński stencils without appealing to an unproved arithmetic classification.
