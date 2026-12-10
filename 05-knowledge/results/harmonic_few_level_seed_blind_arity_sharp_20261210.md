# Exact blind arity when seed probes may use only a few levels

December 10, 2026. Generalizes the [six-contact Boolean obstruction](harmonic_boolean_seed_blind_space_all_types_vandermonde_20261210.md). Suppose seed settings can take **any** real values in \([0,1]\), but every individual experiment uses at most \(\ell\) distinct values across all types. By varying the values, both the detector and the obstruction become stronger than a fixed finite palette. The first blind arity is quadratic in the number of permitted levels, and one extra type can reduce it sharply.

For \(n\) types and \(\ell\ge1\), let \(q_{\min}(n,\ell)\) be the least degree \(q\ge2\) of a nonzero homogeneous symmetric-contact polynomial \(P(x_1,\ldots,x_n)\) whose rooted reports \(\nabla P\) vanish at every vector with at most \(\ell\) distinct coordinates. The polynomial need not be invariant under renaming the types: symmetry refers to the contact slots, as represented by a homogeneous polynomial. Then
\[
 q_{\min}(n,\ell)=
 \begin{cases}
 \infty,&n\le\ell,\\
 \ell(\ell+1),&n=\ell+1,\\
 \min\{\ell(\ell+1),\,\binom{\ell+2}{2}\}, &n\ge\ell+2 .
 \end{cases}
\]
The same threshold applies even if we demand that **every lower contact marginal also vanish**. In particular with three allowed levels, four types first hide an arity-12 contact, but five or more types already hide an arity-10 contact.

## Upper bounds: one forced double clash or two forced clashes

On \(\ell+1\) coordinates take the squared Vandermonde
\[
 \prod_{1\le i<j\le\ell+1}(x_i-x_j)^2.
\]
Any input with at most \(\ell\) distinct values has a repeated pair, forcing a double zero. On \(\ell+2\) coordinates the **unsquared** Vandermonde already suffices:
\[
 \prod_{1\le i<j\le\ell+2}(x_i-x_j).
\]
Among \(\ell+2\) coordinates using only \(\ell\) values there are at least two distinct equal pairs, so the product and all first derivatives vanish. Both polynomials are translation-invariant in the all-ones direction, hence contracting even one slot against the uniform direction gives zero, as in the preceding Vandermonde proof. Add a small perturbation to a strictly positive tensor to obtain two distinct nonnegative arithmetic contact models. If the type law is not uniform, the type masses can be included in the tensor coordinates as usual; the translation vector in the contraction statement is the uniform nonactivation setting.

## Lower bounds: glue pair-identification charts

If \(n\le\ell\) then the experiments cover an open set and no nonconstant polynomial can hide. On \(n=\ell+1\) types, each pair-equality hyperplane is entirely covered by the experiment class. The gradient vanishes there on a relatively open subset and therefore everywhere on it. Euler's identity gives \(P=0\) there too. In coordinates with \(x_i-x_j\) as one variable, this means that the constant and linear coefficients in that variable vanish, hence \((x_i-x_j)^2\) divides \(P\). Distinct pair differences are nonassociate linear factors, so their squared product, of degree \(\ell(\ell+1)\), divides \(P\).

Now identify any one pair of coordinates, and restrict \(P\) to that chart. The restricted gradient vanishes at every \(\ell\)-level input by the chain rule, so the restriction is either identically zero or has degree at least \(q_{\min}(n-1,\ell)\). If it is too low-degree to be nonzero on any chart, every \(x_i-x_j\) divides \(P\), so the full \(n\)-type Vandermonde divides it and forces degree at least \(\binom n2\). Thus
\[
 q_{\min}(n,\ell)\ge
 \min\{q_{\min}(n-1,\ell),\binom n2\}.
\]
Start this at \(n=\ell+2\); the binomial term only grows thereafter, while the two explicit witnesses may be embedded by ignoring any additional coordinates. This proves sharpness in every case. The argument used all real choices of at most \(\ell\) values, not merely \(\ell\) fixed marks. In the finite type detector, each new viewpoint level removes precisely the lower-degree part of the invisible space described by this threshold.
