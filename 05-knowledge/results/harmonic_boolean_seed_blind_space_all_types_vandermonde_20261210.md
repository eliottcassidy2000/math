# The all-type Boolean seed blind space begins at six, with a Vandermonde witness

December 10, 2026. Extends Euler's two-type polynomial obstruction to any number of types. At arity six there is also a three-type relation invisible both to every Boolean one-hop seed probe and to **all lower contact marginals**. The witness is a squared Vandermonde, so its blindness is a precise collision of viewpoints.

Take \(n\) equally weighted types (any positive type masses can be absorbed in the coefficients). A symmetric pure arity \(q\ge2\) contact perturbation is represented by a homogeneous polynomial \(P(x_1,\ldots,x_n)\) of degree \(q\); the rooted one-hop contractions are proportional to the coordinates of \(\nabla P\), with nonactivation \(x_i\) for type \(i\). Call it Boolean-blind if \(\nabla P=0\) on \(\{0,1\}^n\). This is equivalent to invisible rooted one-hop differences, since the all-ones contraction is also among the probes.

The blind space decomposes over exact monomial supports. For a support of size \(k\), put \(t=q-k\). With \(k\ge1\) and \(t\ge0\) the dimension contribution of **one** support is:
\[
\begin{array}{c|c}
 \text{case}&\text{dimension}\\\hline
 k=1 \text{ or }t\le1&0\\
 t=2,\ k=2&0\\
 t=2,\ k\ge3&\binom{k}{2}-k\\
 t\ge3,\ k\ge2&\binom{t+k-1}{k-1}-2k.
\end{array}
\]
The total dimension sums these with weights \(\binom nk\) over \(1\le k\le\min(n,q)\). In particular no nonzero blind perturbation exists for arity \(q<6\), regardless of how many types are allowed. At arity six the dimension is \(\binom n2+4\binom n3+2\binom n4\). For \(n=1\) there is no blindness at any arity.

## Linear algebra behind the formula

Fix a support \(A\) of size \(k\) and write its monomials as \(\prod_{i\in A}x_i^{1+\beta_i}\), with \(\sum\beta_i=t\) and coefficients \(c_\beta\). On Boolean points, each derivative is determined by the coefficients of its multilinearization. The derivative in \(i\) either drops the variable \(i\) (when \(\beta_i=0\)) or keeps it (when \(\beta_i>0\)); hence no different original support contributes to the same coefficient in that derivative. For each \(i\in A\) the two equations are
\[
 \sum_{\beta_i=0}c_\beta=0,\qquad
 \sum_{\beta_i>0}(1+\beta_i)c_\beta=0.
\]
Adding and then summing in \(i\) gives \(q\sum c_\beta=0\). Equivalently the coefficients annihilate the constant function, all zero-indicators \(\mathbf1_{\beta_i=0}\), and all coordinates \(\beta_i\).

For \(t\ge3,\ k\ge2\), these functions have rank \(2k\). Indeed in a vanishing linear combination, compare points \((t-1)e_i+e_j\) and \(e_i+(t-1)e_j\) to see all coefficients of \(\beta_i\) agree. Their common value contributes only a constant. Comparing \(te_i\) with \((t-1)e_i+e_j\) now makes the coefficient of the \(j\)-th zero-indicator vanish; every \(j\) is allowed. Only the one relation \(\sum\beta_i=t\) remains. For \(t=2\), write \(A_i=c_{2e_i}\) and \(E_{ij}=c_{e_i+e_j}\). Combining the equations for each \(i\) gives \(A_i=0\) and \(\sum_{j\ne i}E_{ij}=0\). The unsigned vertex-edge incidence matrix of a complete graph has full row rank for \(k\ge3\), because a left-null vector would satisfy \(a_i+a_j=0\) for every pair, and an odd triangle forces zero. For \(k=2\) the single edge is also forced zero. The cases \(t=0,1\) and \(k=1\) follow at once from the derivative equations. This proves the table. At \(k=4,t=2\) the surviving mode can literally be an alternating 4-cycle of comparison coefficients.

## A six-contact invisible even to every lower marginal

For three types take
\[
 P(x,y,z)=(x-y)^2(y-z)^2(z-x)^2.
\]
At a Boolean point two coordinates coincide. Each such diagonal is a double zero, so *all* first derivatives vanish there. Moreover \(P(x+a,y+a,z+a)=P(x,y,z)\); differentiating gives \((\partial_x+\partial_y+\partial_z)P=0\). This means the tensor contracted against the uniform type direction in one slot vanishes, hence every proper lower contact marginal vanishes. Adding a sufficiently small nonzero multiple to a strictly positive arity-six tensor therefore gives two distinct nonnegative models with identical lower marginals and identical Boolean rooted one-hop reports. A fractional probe with three distinct probabilities detects the difference: \(P\ne0\), so Euler's identity \(xP_x+yP_y+zP_z=6P\) forces some rooted derivative to be nonzero. The lower bound of six here is inherited from the all-type Boolean calculation, not from choosing three types in advance.
