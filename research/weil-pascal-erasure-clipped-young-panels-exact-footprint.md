# Pascal erasures on clipped Young panels: the exact footprint law

The [odd-prime upper-box law](https://github.com/eliottcassidy2000/abstract-structures/blob/5261aef225115e7b58dda4752ef4aee0ac50dacf/abstract-concepts/odd-prime-pascal-erasure-upper-box-footprint.md) holds on any digitwise **lower set** D⊂{0,…,p−1}^m, not only a complete p-ary product. It also holds on every **order-convex** digit set (every interval between comparable retained labels is retained). In particular this covers every ordinary contiguous interval of numeric labels in base p, without padding the physical tape to a power of p.

Use the same Lucas/Pascal matrix, with both row and tape labels in D, over F_p. If E⊂D is erased, the least union of physical supports of any r-dimensional invisible subspace is exactly

    min over distinct a_1,…,a_r in E of | D ∩ (↑a_1 ∪ … ∪ ↑a_r) |.

The clipping is essential and belongs inside the optimization. For the ternary two-digit prefix of length eight, erase labels 2,4,6 (digit vectors (2,0),(1,1),(0,2)). The three distances are **2,4,5**, versus **3,5,6** on the full nine-site panel. For a single erased numeric label a, its clipped box size can be read by a simple digit scan: start at the most significant position of n−1; at each position count choices at least the corresponding digit of a but strictly below the bound digit, multiply by the product of free lower-digit choices, and continue along the equality branch only if its digit is allowed.

## Proof

The inverse of the restricted Pascal matrix is still the signed inverse from the full panel, restricted to D. In the matrix product the only intermediate labels relevant to entry (d,a) satisfy a≤b≤d digitwise; all such b belong to D because d belongs to the lower set. The usual one-digit signed binomial convolution therefore survives tensoring and restriction.

After row and column scaling by signs, the invisible space is the evaluation on D of the span of Newton polynomials N_a(X)=Π_i binom(X_i,a_i), a∈E. Each individual support is exactly D∩↑a. For the lower bound, choose a leading-monomial-echelon basis of the given r-dimensional polynomial space, with distinct leading vectors a_j∈E. For each b in the claimed clipped union, multiply a basis polynomial with a_j≤b by X^(b−a_j). It still vanishes off the chosen physical support inside D.

The key extra reduction for a clipped panel is this: **every monomial outside D can be reduced to smaller terms without changing evaluation on D**. If any exponent is ≥p, reduce by X_i^p=X_i. Otherwise its Newton polynomial vanishes on D by the lower-set property, and has that monomial as its leading term, with only smaller proper divisors below it. Eliminate the largest offending term until the polynomial is supported in D. The leading term X^b of the product already lies in D, so it is untouched throughout. Finally the monomials indexed by D evaluate independently: their triangular change of basis to the Newton polynomials indexed by D has nonzero diagonal, and the Newton evaluation matrix on D is unitriangular. Thus the distinct surviving leading terms give at least the clipped box-union size in independent functions supported on the same physical union. That is the desired lower bound.

## Removing a lower portion as well

For order-convex D let I be its downward closure and J=I∖D. Then J is a lower set: if j∈J and i≤j lay in D, some retained label d≥j from the definition of I would give i≤j≤d, forcing j∈D. Thus D=I∖J is an interval mask. The signed Pascal convolution on D is valid because every intermediate a≤b≤d is retained when a,d are. Now every invisible Newton polynomial indexed in E⊂D vanishes on J, because J is a lower set disjoint from E. In the footprint argument apply the lower-set result on I, where extension by zero on J does not enlarge the actual support. Also ↑a∩J is empty for a∈E, so the clipped box count on I is exactly the count on D. This proves the claimed two-sided clipping rule.

This is a linear shared-tape statement. It does not replace the signed integer folds of Gilbreath, and it does not claim the same inverse for arbitrary nonconvex masks.
