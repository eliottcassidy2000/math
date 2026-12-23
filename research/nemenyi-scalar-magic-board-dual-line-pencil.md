# Scalar high-moment boards as dual split line pencils

After the [collinearity theorem](nemenyi-high-moment-board-collinear-rigidity.md), scalar high-moment charts remain. There is an exact dual algebraic description that makes constraints on their slopes and intercepts explicit.

Let x_ij be d² pairwise distinct real numbers, with identical power sums through d−2 on every row and column. Newton identities give
P_i(X)=∏_j(X−x_ij)=H(X)+a_iX+b_i,
Q_j(X)=∏_i(X−x_ij)=H(X)+c_jX+e_j,
where H is monic degree d with its linear and constant terms set to zero. Shared entries imply
x_ij=(e_j−b_i)/(a_i−c_j).
Indeed a_i=c_j would force b_i=e_j and identical root sets, impossible for distinct entries with d≥2.

Define split homogeneous-in-leading-degree line products
F(X,Y)=∏_i(Y+a_i X+b_i), G(X,Y)=∏_j(Y+c_j X+e_j).
On Y=H(X), their restrictions are respectively the products of the P_i and Q_j, which coincide exactly. Hence F−G is divisible by Y−H(X) in R[X,Y]. Its total degree is at most d and the divisor has total degree d. It follows that
[
F(X,Y)-G(X,Y)=\kappa(Y-H(X))
]
for one constant κ≠0. Nonzero follows from unique factorization: F=G would identify the line lists, contrary to the disjoint row/column root sets except for their one shared label.

Conversely suppose there are real line lists satisfying this identity, with H monic of degree d, all a_i≠c_j, and all d² cross intersection X-coordinates distinct. At a cross intersection F=G=0; hence Y=H(X). Each row and column line then has d distinct intersections with the graph and the corresponding monic polynomial is precisely its product over those labels. All first d−2 moments agree by Newton. Thus this is an equivalence, not just a necessary condition.

## The slope and mixed-moment constraints

Taking the leading homogeneous part gives
∏_i(Y+a_iX)−∏_j(Y+c_jX)=−κ X^d.
Thus the two slope lists are disjoint real ideal power-sum trades (moments through d−1 agree), with product difference determined by κ. More strongly, all e_r(a_iX+b_i) and e_r(c_jX+e_j) agree for r≤d−2, and the r=d−1 difference is the constant κ. Newton identities show that the mixed moments of slope and intercept through total degree d−2 agree; at total degree d−1 every moment involving a positive power of the slope agrees too. Only the pure intercept moment can differ, by (−1)^d (d−1)κ. Equivalently
∂²_Y F=∂²_Y G and ∂_Y F−∂_Y G=κ.
The real-rooted slope polynomials differ by a nonzero constant; thus when their roots are simple they lie one apiece in successive monotonic intervals of the common primitive, with opposite local ordering in consecutive intervals.

This rewrites the scalar problem as two split real line arrangements whose entire intersection grid lies on a single polynomial graph, with a constant difference of first polar derivatives. It suggests studying the permissible real split pencils instead of treating the d² entries as unconstrained unknowns. It does not supply a new scalar chart or any result about prime gaps.

Three archive connections: [slope-W strand drift](https://github.com/eliottcassidy2000/math/commit/97f7fb63b999a5cd5005699ff9879ece7eede39f), [resultant nonvanishing and tuned multinomial ratio](https://github.com/eliottcassidy2000/math/commit/66e3681413ab5b1622ff29755090189b020d74e9), [rank-one signed tournament pencil](https://github.com/eliottcassidy2000/math/commit/1aeb87fe0beebf0d38eadd24acd4e34aed16014f). This is a dual version of the common-cell ideal Prouhet trade, not an identification with the tournament sign pencil.
