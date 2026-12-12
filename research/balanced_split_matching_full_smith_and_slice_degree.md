# Full Smith filtration of balanced-split matching reads

Let \(R\) be the integer matrix whose rows are perfect matchings of \(2k\) labels and whose columns are unordered balanced splits, with entry 1 for crossing. Its nonzero Smith factors are precisely
\[
2^e\quad\text{with multiplicity}\quad
\binom{2k-1}{k-1-e}-\binom{2k-1}{k-2-e}
\qquad (0\le e\le k-1).
\]
Negative lower indices mean zero. More intrinsically, fix a label \(r\) to orient the splits. A parity pattern has an integral lift whose reads vanish modulo \(2^{k-1-d}\) if and only if the pattern is a polynomial of degree at most \(d\) on the slice of \((k-1)\)-subsets of the other \(2k-1\) labels. This identifies every layer, rather than only its dimension.

## The contraction derivative

Write \(n=2k-1\), \(m=k-1\), and use the half containing \(r\) to encode a split by \(S\in\binom{[n]}m\). Select a pair \(a,b\ne r\). Restrict the reads to matchings containing \(ab\), then delete that pair. On the smaller slice the new weight at \(T\) is \(x_{T+a}+x_{T+b}\). Thus a lift invisible modulo \(2^{k-1-d}\) has each swap derivative in the \((d-1)\)-st invisible layer of the smaller bank. For \(d=0\) these derivatives vanish modulo two by the [sharp precision theorem](https://github.com/eliottcassidy2000/math/blob/d86972f0a56e2ce17832a4fcd44bd063921a13dd/research/balanced_split_matching_optimal_dyadic_triangle_recursion.md) on \(2(k-1)\) labels, so the pattern is constant on the connected swap graph. The case \(k=1\) is immediate. For \(d>0\), induction makes every swap derivative a polynomial of degree at most \(d-1\). In particular the original pattern sums to zero on every \((d+1)\)-swap cube: use one swap for the derivative and vary the other \(d\) disjoint swaps. A cube uses one endpoint from each of its marked pairs and holds the other selected labels fixed.

Conversely every degree-\(d\) polynomial has a required lift. For an indicator monomial of degree \(j\le d\), use its literal 0/1 lift. A matching read counts extensions of the half containing \(r\) in which its \(j\) specified labels are present. The count is zero if they conflict, and otherwise it is a power of two with exponent at least \(k-1-j\), because specifying one label fixes at most one of the initially \(k-1\) open matching pairs. Add the monomial lifts.

## Why the cube test is complete, in characteristic two

For a subset \(S\), greedily pair selected labels with earlier unselected labels whenever possible. If there are at least \(d+1\) pairs, choose \(d+1\) and form the corresponding cube with the other members of \(S\) fixed. Its latest subset in the order comparing largest differing labels is exactly \(S\). Hence these cube constraints are linearly independent. The number of \(S\)'s with fewer than \(d+1\) pairs is \(\binom nd\): writing selected as an up-step and unselected as a down-step, this condition means the path reaches height \(m-d\) (equal to at least that many unmatched selected labels). Reflect the path up to its first hit of this height. The result has \(d\) up-steps, and the inverse first-hit reflection is defined because its endpoint is below \(-(m-d)\). For \(d=m\) take the zero-height reflection as the identity. Thus the cube kernel has dimension at most \(\binom nd\).

For the reverse dimension bound, choose monomials indexed by subsets \(B=\{b_1<\cdots<b_j\}\), \(j\le d\), with \(b_i\ge2i\). There are \(\binom nj-\binom n{j-1}\) at rank \(j\) by the usual ballot reflection, hence \(\binom nd\) total. They are independent on the slice: in a putative relation choose the earliest nonzero monomial \(B\) of its top degree \(j\). Pair every member of \(B\) to a distinct earlier unselected label and freeze \(m-j\) other selections outside the pairs. Summing over this \(j\)-swap cube kills lower-degree monomials. A rank-\(j\) monomial survives only if it picks one endpoint of every pair, so it is at most \(B\) in the order above. Only the selected \(B\) has nonzero coefficient among those possibilities, giving a contradiction. These dimension bounds show that vanishing of all required swap cubes is exactly low degree.

## Read off the Smith factors

For an integer matrix with Smith valuations \(e_i\), the dimension of the mod-two patterns that admit a lift in the kernel modulo \(2^t\) is \(\#\{i:e_i\ge t\}\), by unimodular changes of basis. The slice result gives \(\binom{2k-1}{k-1-t}\) for \(0\le t\le k-1\); sharp precision gives zero for \(t=k\). Subtract consecutive tails to get the stated multiplicities. There are no odd factors, since the sharp inverse supplies an integer row combination equal to \(2^{k-1}\) times each coordinate vector.

In particular the shallow rank is Catalan. The deepest layer is constant; the next layer consists of affine functions of the labels. The full filtration continues exactly in this manner, up to degree \(k-1\).