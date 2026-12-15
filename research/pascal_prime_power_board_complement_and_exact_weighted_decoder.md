# Pascal complement and exact weighted decoding over any prime field

**PROVED for a supplied Pascal observation bank.** The [binary complement theorem](https://github.com/eliottcassidy2000/math/blob/53c105af1e6711ebbe9f86c79d167f1fcbd9df91/research/gilbreath_pascal_exact_complement_duality_20261215.md) and [binary min-sum decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/493d449d3e1dc02ecb283e7410584a3a04167d6a/abstract-concepts/pascal-pair-min-sum-exact-suffix-error-radius.md) extend from pairs to p-point fibers. This is a digit-ordered Cartesian evaluation code; compare [affine Cartesian codes](https://arxiv.org/abs/1202.0085), which instead use a total-degree cutoff. Here the ordered prefix is what permits the exact weighted recursion.

## Same-label duality

Fix a prime p, M=p^k, and write C_r for the span of the first r columns of (binom(d,j) mod p)_(0<=d,j<M). The matrix is unit lower triangular. Writing row and column indices in base p, each coefficient is the product of the digit coefficients. This follows by extracting coefficients from (1+T)^d=∏(1+T^(p^i))^(d_i) in characteristic p. The inner product of columns i,j factors as a product of digit sums
```
Σ_(a in F_p) binom(a,i_l) binom(a,j_l).
```
If i<r and j<M−r, then i+j<=M−2. At least one digit must have i_l+j_l<p−1, since otherwise the weighted sum of the digit sums reaches M−1. At that digit the summand is a polynomial of degree below p−1 (the two factorials are units), and its sum is zero in F_p. Hence C_r^⊥=C_(M−r), on the *same* depth labels. The rank on S is exactly r−|S^c|+rank(C_(M−r) restricted to S^c), by the shortening/puncturing argument. In particular at width M−2 two missing rows are harmless exactly when their lowest digits differ, so for odd p this is not an even/odd criterion.

## Exact weighted distance

Let each residue have nonnegative weight w, and define distance as minimum weight of the nonzero coordinates of a nonzero codeword. Allow zero weights; they represent absent reports. Define distance of width zero as infinity. For M=1 the nonzero width has distance w_0; for r=M the whole code is available so distance is min w.

For M=pH and 0<r<M write r=qH+t with 0<=q<p and 0<=t<H. At a fixed lower-digit tuple i the p-point fiber is evaluated by an arbitrary polynomial in its high digit of degree <q, plus the basis polynomial binom(x,q) times a leading coefficient h_i, where h is a length-H word of width t. This follows by splitting the index j into its high digit and low digits. All the lower q polynomials can be chosen independently in each fiber because their full lower-digit evaluation matrices are invertible. If h_i≠0, any q distinct roots can be prescribed while keeping the prescribed leading term: choose a scalar times the product over those roots. Thus the minimum nonzero support in that fiber is the **p−q cheapest** points. If h_i=0 and that fiber is chosen nonzero, the corresponding minimum is the **p−q+1 cheapest** points when q>=1.

Let w'_i be the sum of the p−q cheapest weights in fiber i. Then the whole minimum is
```
D_r(w) = min(
    min_i sum of the p−q+1 cheapest weights in fiber i  [if q>=1],
    D_t(w')
).
```
Discard the first branch when q=0. The first branch places the only nonzero polynomial in a single fiber; the second chooses h first and then uses the local optimum in every active fiber. This proves equality, not a lower bound based on equal multiplicities. For p=2 this is exactly the paired min-sum rule.

**Full-board formula.** For unit weights and p^j<=r<p^(j+1)<=M with b=floor(r/p^j), the distance is p^(k−j−1)(p−b+1). At the top nonzero digit q, the lower-width code C_t has distance at least 2 if t>0: all its words sum to zero by complement duality with the constant column and hence cannot be supported on one row. Thus the first branch p−q+1 wins or ties (2(p−q)>=p−q+1). At the levels with q=0 the weights are multiplied by p. For r=M the distance is 1. For example, on M=27 ternary depths, width 9 has distance 3, width 20 has distance 2, and width 25 has distance 2 as well. A guarantee against f bad reports and e erasures is 2f+e<D_r for integer multiplicities, in this modular code model.

## Exact decoding with arbitrary per-symbol costs

At each fiber and each candidate h_i in F_p, minimize the supplied cost over all p^q choices of the lower coefficients of its univariate polynomial. Treat the resulting minimum as the cost table for symbol h_i and recurse once on width t, then back-substitute a local minimizer at each fiber. If t=0, use only h_i=0. When r=M take the cheapest symbol at each position directly. Induction on digit count proves optimality. For fixed p, this is linear in the number of residues after loading cost tables, with a constant depending on p; it is not claimed polynomial in log p. Replay independently compared weighted distances to exhaustive codewords on 264 instances and checked 6,612 cross-width column pairings.

**Gilbreath boundary:** the original signed-tie stencils reduce to Pascal mod **2**, because signs are then invisible. No analogous identification of an arbitrary signed stencil mod an odd prime is asserted here. The odd-prime result applies to literal Pascal reports or to any separately verified stencil transformation. None of the tests predicts a tie, an actual-prime gap, or the next wall value.
