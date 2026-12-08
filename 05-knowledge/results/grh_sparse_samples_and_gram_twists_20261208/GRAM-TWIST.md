# An integral diagonal twist that removes local Gram cancellation

This attacks the determinant step in the independent GRH project. In the [Rubinstein outline](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/rh-outline.pdf), Sections 8 and 14, the proof uses genuine arithmetic comparison lifts and twists. This note proves a more elementary result about *cancellation in a fixed Gram matrix*. It does not construct the comparison lifts, and does not substitute for the arithmetic lower bound there.

## The theorem

Let \(V\) be an \(N\times d\) full-rank matrix with entries in a number field \(E\) which is totally real or CM. Interpret \(\bar z=z\) in the real case and as CM conjugation in the CM case. Fix any finite set \(S\) of finite places and define
\[
 m_\mathfrak p=\min_{|I|=d} v_\mathfrak p(\overline{\det V_I}\det V_I),
\]
omitting zero minors. There is a single totally positive algebraic-integer diagonal matrix \(W\) over a cyclotomic extension of \(E\), such that
\[
 v_\mathfrak P(\det(V^*WV))=m_\mathfrak p
 \quad(\mathfrak p\in S,\ \mathfrak P\mid\mathfrak p),
 \qquad
 0<\sigma(W_{ii})\le4
\]
at every archimedean embedding, where the extension is unramified at the marked places and valuations are discrete. Thus all prescribed places simultaneously see exactly the smallest available Plücker-minor valuation, with archimedean loss at most \(d\log4\) per embedding:
\[
 0<\det(V_\sigma^* W_\sigma V_\sigma)
       \le 4^d\,\det(V_\sigma^* V_\sigma).
\]
It applies simultaneously to any finite list of matrices by taking the largest ambient degree below. If \(V\) is a rational integer matrix, \(m_p\) is simply twice the least valuation of its nonzero maximal minors. For CM matrices use the displayed product, not twice a valuation, when conjugation exchanges places.

## Proof

Put \(b_i=2^{i-1}\) and \(W_{ii}=2+\zeta^{b_i}+\zeta^{-b_i}\), for \(\zeta\) of a sufficiently large odd prime order \(M\). All conjugates of these weights are positive and at most 4. Cauchy–Binet gives a Laurent polynomial
\[
 G(Z)=\sum_{|I|=d}\overline{\det V_I}\det V_I
                     \prod_{i\in I}(2+Z^{b_i}+Z^{-b_i}),
 \qquad G(\zeta)=\det(V^*WV).
\]
At a fixed marked place divide by a local uniformizer to the power \(m_\mathfrak p\), then reduce. The result is a nonzero Laurent polynomial: among the coefficients that survive, take the subset with largest \(\sum_{i\in I}b_i\); that subset is unique by binary expansion, and its leading monomial cannot be canceled. The reduction is nonzero in any residue characteristic. Multiplying by \(Z^{B}\) with \(B=\sum_i b_i=2^N-1\) gives a polynomial of degree at most \(2B\).

If \(q=N\mathfrak p\), take \(M>q^{2B}\) for each marked place. At any place of the full cyclotomic extension above \(\mathfrak p\), \(\bar\zeta\) has exact order \(M\), since its order is prime to the residue characteristic. Its degree over the original residue field is \({\rm ord}_M(q)>2B\): otherwise \(M\mid q^j-1\) for some \(j\le2B\). So the normalized polynomial cannot vanish on it. The extension is unramified there because \(M\) is different from the residue characteristic. This proves every equality, and the archimedean upper bound follows from \(0<W_\sigma\le4I\). The enormous degree is irrelevant to the stated **normalized** upper log cost; it could be very relevant to a proof that needs bounds on field degree or a conductor.

There is a small local version: at an odd prime one can use weights in \(\{1,2\}\), possibly chosen differently at different places, since the normalized Cauchy–Binet polynomial in the separate weights is nonzero and multiaffine. Evaluation on all binary choices is injective on multiaffine polynomials. Some successful choice changes at most \(d\) coordinates from 1: express the polynomial in \(w_i-1\), take a nonzero coefficient of minimal support, and set precisely those coordinates to 2. The cyclotomic argument is what supplies one positive integral weight vector globally.

## A two-sided comparison corollary

Replace the constant 2 in the weights by 3. Noncancellation at all marked places is unchanged, while now \(I\le W_\sigma\le5I\). Given two full-rank matrices of the same column rank, the same cyclotomic parameter can be used even if their row counts differ. At every marked finite place the valuation of the resulting Gram **ratio** is exactly the difference of the two minimal minor-product valuations; the archimedean log ratio differs from its unweighted value by at most \(d\log 5\) at every conjugate. Thus a finite prescribed comparison can be de-cancelled simultaneously with a small two-sided archimedean cost. For square matrices with a common ambient space the diagonal factor cancels from the ratio identically. For rectangular ones the theorem does not control extra valuations of the denominator outside the marked set. The finite-place budget would have to account for those before applying a product-formula lower bound to the ratio.

## What this estimates and what it cannot estimate

For integral rational \(V\), let \(g=\gcd_I|\det V_I|\). With the weighted Gram determinant viewed as an algebraic integer, its geometric mean over embeddings is at least \(g^2\) by ideal divisibility; the theorem makes the normalized determinant free of extra cancellation at every specified \(p\). This separates unavoidable divisibility of all marked minors from cancellation among them. Example \(V=(1,2)^T\): the unweighted Gram determinant is 5 even though the least minor valuation at 5 is zero. Weighting by \(1,2\) gives 9, retaining real positivity and removing the spurious factor.

This does **not** estimate \(g\), or compare two theta lifts with different integral coordinate data. In particular an arbitrary bias in the tournament tree model can have exactly the same local minimal valuations as nearly balanced data. The matrix above carries markings of actual coordinates and all maximal minors, not merely their edge totals. The required GRH comparison still needs the large common main term on both sides, uniform denominator control when completing a basis, and the arithmetic relation between twists supplied in the known proof by automorphic and \(L\)-value input. Nor can one ignore new prime divisors of a comparison denominator outside the chosen set. The theorem is a precise candidate for removing **one** source of cancellation if an independent comparison map can be built; it is not that map.
