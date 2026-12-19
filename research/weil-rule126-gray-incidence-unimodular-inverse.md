# Rule 126 Gray incidence has a sparse integral inverse

The [joint live-column law](https://github.com/eliottcassidy2000/abstract-structures/blob/603a717653fda3b7094240b412af54d52f682d7d/abstract-concepts/rule126-joint-live-columns-gray-incidence.md) associates one incidence row to each fine backward offset r in an aligned 2^k-column panel, with the coarse offset e fixed and live. In Gray coordinates g the row marks exactly the g satisfying g_j=1 XOR r_(j+1) at each selected bit r_j=1, using the fixed upper offset bit as r_k. Let M map a vector of column weights to these 2^k row sums. Then M is unimodular and:

* Every entry of its inverse is 0 or ±1;
* The inverse column for the offset r has exactly 2^popcount(r) nonzero entries; total inverse support is 3^k;
* Its inverse has exact max-norm amplification F_(k+2), where F_1=F_2=1. Moreover that bound is attained for signed measurement errors, including integral unit errors.

Thus the coarsely identical row occupancies do not lose the underlying weights if the named rows are retained. The arithmetic is different from the [Stern/Calkin–Wilf column counts](https://github.com/eliottcassidy2000/math/blob/2cabe41cf4b32fcfbd30a2248c262decc8a2cc26/research/rule126-dyadic-live-column-stern-brocot-count.md): this Fibonacci number measures the inverse sensitivity. Compare the [marked versus unmarked read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) and [boundary conventions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). This is an incidence identity for fixed public Rule 126 panels, not about the Rule 30 prize trace.

## Two-block proof

Write M_k^0 and M_k^1 according to the upper offset bit. Split both rows and Gray columns on their high bit, with the 0 block first. If the high bit of r is 0, the high Gray bit is free and the lower panel has boundary bit 0. If it is 1, the high Gray bit must be 1 XOR e and the lower panel has boundary bit 1. Thus with A=M_(k−1)^0 and B=M_(k−1)^1,
```
M_k^0 = [ A A ; 0 B ],       M_k^1 = [ A A ; B 0 ],
(M_k^0)^−1 = [ A^−1 −B^−1 ; 0 B^−1 ],
(M_k^1)^−1 = [ 0 B^−1 ; A^−1 −B^−1 ].
```
At k=0 both are [1]. The block formulas prove integrality, the entry bound and unimodularity. An offset with leading 0 inherits the support of the corresponding column of A^−1; one with leading 1 doubles support of a column of B^−1. The only nonzero coefficients are signs, so this reasoning works unchanged over any field.

For each lower Gray word, write (a,b) for the inverse row support sizes in its two boundary phases. Appending a high Gray bit gives (a+b,b) for 0 or (b,a+b) for 1. Starting at (1,1), the sorted pair after k steps is bounded by (F_(k+1),F_(k+2)); the smaller new entry is ≤ the larger old one, and the larger new one is their sum. The all-one Gray word attains equality by keeping b the larger entry at every step. For the inverse max-norm, pick measurement errors with exactly the signs in a maximizing inverse row so all its absolute values add.

Independently formed the incidence directly from the Gray predicate and multiplied it by these inverses for k=0,…,8 and both boundary bits: all 174,762 entries of the identity products agreed. The inverse maximum, total support and every column support also matched.
