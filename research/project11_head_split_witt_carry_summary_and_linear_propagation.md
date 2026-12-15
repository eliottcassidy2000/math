# Which head-split carries have to be named in a short Witt window?

**PROVED for the specialized Witt charts.** The [first degree-p obstruction](https://github.com/eliottcassidy2000/math/blob/bf17db1ebf1ad39dded437aa068704c39a3ce57c/research/project11_witt_degree_p_shear_carry_obstruction.md) shows that merging the two head increments loses information. In degrees up to p²−1, **one** extra scalar restores the whole head-split part, even after subsequent Witt addition. Its first propagation into digit two occurs at degree 2p−1.

## Compress the whole split, then translate

Let H=Σ_i [h_i] be the Witt sum of named head-only increments. Its digit H_j is an integer homogeneous polynomial in the h_i of ordinary total degree p^j: this follows immediately by scaling every h_i by a common Teichmüller scalar, or inductively from the ghosts. Thus in any truncation at total degree W<p^r, H is determined by its first r digit polynomials. Substituting H into any other fixed integral Witt polynomial respects the total-degree truncation, since a polynomial substitution cannot lower the degree of an already negligible summand. In particular for W<p² take just
```
S = Σ_i h_i,
C = (Σ_i h_i^p − S^p)/p mod p.
```
The second expression is evaluated over the integers before reduction. In this window H=[S]+V([C]); the raw positive digits H_j with j>=2 disappear. The identity [S]+V([C])=(S,C,0,...) follows from the ghost formula over the integer polynomial ring, so it is valid over every residue field.

This sharpens the input-data statement for Project 11: fixing S and the named C suffices for the split even when a base and arbitrary independent positive-slot increments are subsequently added. It does not eliminate the need to read those other inputs. For two heads and width at least p, C is not a function of S in the formal polynomial ring (the mixed coefficient on w^(p−1)u is −1). More generally, when there are at least r algebraically independent head variables, the first r summary polynomials are algebraically independent over an algebraic closure of F_p. Differentiate the integral ghosts and divide at level j by p^j: the Jacobian rows are obtained from the rows (h_i^(p^j−1)) by invertible lower-triangular operations over the polynomial ring. Here the row j=0 is all ones. For r chosen columns, the resulting generalized Vandermonde determinant is nonzero because the exponents p^j−1 are distinct and the signed permutations are distinct monomials. This is a formal result; it is not a claim about pointwise independence on the finite prime field.

## First propagation beyond digit one

Write A for the output with C erased (the fixed base, other increments, and [S] already added). Its positive digits vanish when the increments vanish if the fixed base is Teichmüller, as in the third-frame chart. Treat an independent variable c as the digit-one carry. For Z=A+V([c]) let d_j=∂Z_j/∂c at c=0. Differentiating ghosts *before* reduction gives
```
d_0=0,  d_1=1,
d_j=−Σ_(1<=i<j) A_i^(p^(j−i)−1) d_i     (j>=2).
```
Indeed, the derivative of the input ghost after dividing by p^j is c^(p^(j−1)−1), equal to 1 at c=0 only for j=1. This calculation is integral and avoids formal division in F_p.

If each positive A_i has order at least 1 in the increments, d_j has order at least (j−1)(p−1). At that exact degree its possible leading term is (−1)^(j−1) times the product of the linear parts of A_1,...,A_(j−1), each to power p−1. This follows by expanding the recurrence into paths: a jump of length k contributes at least p^k−1, strictly more than k(p−1) for k>1. Only the chain of unit jumps can contribute at the claimed minimum.

There is no nonlinear-carry issue for W<2p: substituting c=C kills c² because C has degree p. Thus, with the head base fixed as in the source chart, the entire split correction through degree 2p−1 is
```
digit 0:       0
digit 1:       C
digit 2:       − C · (linear part of A_1)^(p−1)
digits j>=3:   0.
```
For [−1]+[w]+[u] with no independent positive increments, the linear part of A_1 is −(w+u), so the digit-two term is −C(w+u)^(p−1). It is nonzero in the formal ring for odd p. Below 2p−1 digit two still cannot see the split, even though digit one already sees it at p. This gives a precise first new mark in addition to the [short third-frame chart](https://github.com/eliottcassidy2000/math/blob/c50ff3aedd12ff2009da7a834943953d97acd785/research/project11_third_shear_short_head_derivatives_logarithmic_normal_form.md).

At width 2p or more, nonlinear powers of c may enter. At width p² a new head summary digit H_2 can enter independently if enough heads vary. None of these finite formal statements controls the full capped auxiliary, a field-chosen input, or a common bounded pivot.
