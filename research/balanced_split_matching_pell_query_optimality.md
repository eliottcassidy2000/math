# The Pell query count is optimal for exact signed matching inverses

A size-\(k\) perfect-matching bank reads signed balanced split weights on \(2k\) labels. An *exact signed inverse* for a specified split \(A\mid A^c\) is an integer combination of full matching reads equal, on every input, to \(2^{k-1}x_{A\mid A^c}\). Its cost counts signed reads with multiplicity, i.e. the \(\ell^1\)-norm of the matching coefficients. The minimum cost is
\[
  \frac{(1+\sqrt2)^k+(1-\sqrt2)^k}{2}.
\]
The [four-label switch inverse](https://github.com/eliottcassidy2000/math/blob/119656b7247d042227f4cb1580b99866bb0fd932/research/balanced_split_matching_integer_switch_inverse_sharp_all_orders.md) attains it. Here is the lower bound.

Group the coefficient vector \(c_M\) by \(h\), the number of pairs inside \(A\), and let \(C_h=\sum_{M:h_A(M)=h}c_M\). Average the vector over permutations separately within \(A\) and \(A^c\). The inverse remains exact, and each \(C_h\) is unchanged. The averaged coefficients are unique: the overlap-\(j\) equations in the [closed inverse](https://github.com/eliottcassidy2000/math/blob/78efc32753df6bbaae9e59285c112e9f785d89f9/research/balanced_split_matching_closed_inverse_dyadic_precision.md) are triangular with nonzero diagonal as \(0\le j,h\le\lfloor k/2\rfloor\). Thus an individual coefficient in averaged class \(h\) is \((-1)^h2^{k-1}/(k!\binom{k-1}{h})\). The class size is \(k!^2/((k-2h)!4^h(h!)^2)\), by choosing and pairing the internal labels on both sides and bijecting the remaining labels. Hence every exact inverse satisfies
\[
 C_h=(-1)^h2^{k-1}\frac{k}{k-h}\binom{k-h}{h}\,4^{-h}.
\]
In particular, the signed orbit sums are fixed even when the inverse deliberately breaks the symmetry.

Finally \(\sum_M |c_M|\ge\sum_h |C_h|\). The polynomial \(L_k(z)=\sum_h\frac{k}{k-h}\binom{k-h}{h}z^h\) obeys \(L_k=L_{k-1}+zL_{k-2}\), \(L_0=2,L_1=1\), from Pascal's identity. Evaluating at \(z=1/4\) and multiplying by \(2^{k-1}\) yields the Pell expression. For example, at \(k=4\) the forced signed class totals are \((8,-8,1)\), strengthening the elementary \(15\)-read lower bound to \(17\).

This is optimality for the signed read count **with repetitions**, not necessarily for distinct queried matching positions with arbitrary weights. Nor does it rule out a shorter decoder required to be correct only modulo \(2^k\), as opposed to an exact numerator identity over the integers.