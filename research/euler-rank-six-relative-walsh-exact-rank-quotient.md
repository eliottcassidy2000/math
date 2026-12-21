# The hidden Walsh rank splits into two quartic ranks and one residual pairing

Refine the [hidden quadratic register](rank-six-seven-probe-relative-walsh-hidden-quadratic-register.md). In its notation, write Q(a,b)=aᵀ L b + a_[2]ᵀ C b + aᵀ D b_[2], where a_[2] and b_[2] contain the fifteen square-free quadratic monomials. Then the binary rank of the entire 63-by-63 table is exactly

```
rank C + rank D + rank( L restricted to ker Dᵀ × ker C ).
```

Here ker Dᵀ and ker C are subspaces of the two six-dimensional shores, and the last rank is the rank of a bilinear pairing on those subspaces. In particular the original bound 12 is attained **iff both quartic coefficient maps have full rank six**. If both have rank five, for example, the exact rank is 10 or 11, depending on one pairing bit. A single full-rank quartic map makes the last term vanish.

Proof. Evaluating the 21 nonconstant monomials of degree at most two on the 63 nonzero points gives a matrix of full column rank: a relation vanishing there also vanishes at zero, and uniqueness of Boolean algebraic normal form finishes the argument. Thus the table and its coefficient block [L D; C 0] have the same rank. As a map on column features (b,q), the block sends them to (Lb+Dq,Cb). Project to Cb, of rank rank C. Its image kernel consists of (L b+D q,0) for b∈ker C and arbitrary q. Its dimension is rank D plus the rank of the induced map ker C→F₂⁶/im D. Pairing the quotient target with ker Dᵀ identifies that last rank with the restricted L above. Equivalently the formula only keeps the part of the bilinear comparison that neither quartic bank already sees.

For an asymmetric search the exact rank follows from the two 15-by-6 coefficient banks and a residual pairing of dimension at most (6−rank C) by (6−rank D). No cyclic or asymmetric witness is asserted. The argument concerns the relative composition, not the intrinsic third contraction.
