# When can reordered Frobenius factors be replaced by commuting ones?

A sharp consequence and converse to [Cauchy's determinant/precision theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797033433051429). Work over a DVR with uniformizer \(h\), with integral full-rank square factors \(F_1,\ldots,F_\ell\). Let \(D=\sum_i v(\det F_i)\), invariant under reordering. If **each additive commutator** \(F_iF_j-F_jF_i\) is divisible entrywise by \(h^{\lfloor D/2\rfloor}\), every permutation has the same Smith list. This threshold is optimal even in rank two when all \(D\) factors have determinant order exactly one.

The sufficiency uses adjacent exchanges: with ordered prefix \(P\) and suffix \(Q\), an exchange changes the product by \(P[F_i,F_j]Q\). Integral factors cannot reduce the common entry valuation, so the congruence of the full products at the claimed precision holds throughout. At that precision the clipped Smith exponents and \(D\) determine the full list: if only one exponent is clipped its value is forced; if at least two are clipped, at most one extra unit of valuation remains. For a particular route one can instead test the *transported* commutator \(P[F_i,F_j]Q\). It may vanish even when the local commutator does not. One cheap bound adds the entry-valuation minima of prefix and suffix to that of the commutator.

Scalar common factors need not consume the reorder budget. Set \(s_i=\min_{a,b}v((F_i)_{ab})\), \(S=\sum s_i\), and rank \(n\). Strip \(h^{s_i}\) from each factor; the residual determinant order is \(D-nS\). The sufficient bound on the original pair \(i,j\) is \(s_i+s_j+\lfloor(D-nS)/2\rfloor\). Apply the criterion at the normalized scale and then add \(S\) to every output exponent.

## Sharpness with only simple losses

For \(D\ge2\), put \(k=\lfloor D/2\rfloor\), \(a=k,b=D-k\), \(X=\operatorname{diag}(h,1)\), \(Y=\operatorname{diag}(1,h)\), and \(Y_*=(I+h^{k-1}E_{21})Y\). Use \(a\) copies of \(X\), \(b-1\) copies of \(Y\), and one \(Y_*\). These \(D\) factors all have determinant \(h\), and their pairwise commutators vanish mod \(h^{k-1}\). But the orders
\[
             X^a Y_*Y^{b-1}\quad\text{and}\quad Y_* X^aY^{b-1}
\]
have the same diagonal \((h^a,h^b)\) and different lower entries \(h^{k-1}\) and \(h^{a+k-1}\). Their first Smith exponents are \(k-1\) and \(k\) respectively. This fixes the same marked factor multiset and the same determinant, not just two products with unrelated factorizations.

## The complete order spectrum in a rank-two triangular model

Allow \(a,b\) copies of \(X,Y\) and any fixed multiset of lower shears \(I+c_i h^{t_i}E_{21}\), with units \(c_i\) and \(t_i\ge0\). Set \(s=\min_i t_i\) (\(+\infty\) if there are no shears). Over all permutations the smaller Smith exponent takes **exactly every integer**
\[
       \min(a,b,s)\ \le \lambda_1\le \min(a,b),
        \qquad \lambda_2=a+b-\lambda_1.
\]
In an arbitrary order the lower entry is
\[
 \sum_i c_i h^{t_i+\#Y\text{ before }i+\#X\text{ after }i}.
\]
There are no products of shears in the lower entry because \(E_{21}^2=0\), also after inserting diagonal factors. This gives both endpoints of the bounding inequality, independent of cancellation. To attain a chosen value below \(\min(a,b)\), put all but a minimal-cost shear before every diagonal, so their terms are divisible by \(h^a\). Put all copies of \(Y\) at the end and slide the distinguished shear across the \(X\)'s until \(s+\#X\text{ after it}\) equals the desired exponent. Its term then cannot cancel. The upper endpoint is attained by placing all shears first. Thus there are no gaps even if in some orders several terms at the same valuation cancel.

These are comparisons of finite local integral products. They identify when permuting the ordered germs preserves the Smith read, not an arithmetic positivity result or proof of a solid Habiro comparison.
