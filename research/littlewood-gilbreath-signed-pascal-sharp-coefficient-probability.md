# Exact extreme coefficients in a strictly signed Gilbreath triangle

The [signed inverse](https://github.com/eliottcassidy2000/math/blob/b241846a9f6e0f4fc9c5924f3a2a726a4e005017/research/gilbreath-full-signed-triangle-integral-lift.md) realizes every strict comparison-sign array by positive integral rows. Fixing a sign array turns the apex into a linear form on the n+1 top heights:
```
apex = Σ_(i=0)^n w_i x_i .
```
The [actual two-hole prime alias](https://github.com/eliottcassidy2000/math/blob/88348fbd687c547b76cfe71632f4f9e8fd7eb5fc/research/littlewood-gilbreath-strict-signed-prime-window-two-hole-alias.md) uses one such coefficient vector. Here are two exact statistics of the **free-sign comparison**, i.e. independently fair strict signs, not a model asserted for actual prime gaps.

1. Always |w_i|≤binom(n,i), with equality on an exact fraction **2^(−i(n−i))** of sign arrays. Simultaneous equality at every i holds exactly for signs constant on each whole comparison row. Those arrays number 2^n.
2. The covariance matrix is **tridiagonal**, even though coefficients come from shared paths. Its diagonal entries are binom(n,i), its i,i+1 entries are −binom(n−1,i), and all other entries vanish. Thus the algebraic mean square of the signed apex on a fixed vector x is
```
Σ_(i=0)^(n−1) binom(n−1,i) (x_(i+1)−x_i)^2 .
```
This fixed-vector averaging runs the signed linear maps, not the absolute-value operation with independently resampled feasible signs on that same vector.

## Path proofs

Reverse the comparison triangle from apex to top heights. At each comparison node its sign multiplies the difference of its two parents; moving left incurs a fixed extra minus and moving right does not. Every path to top index i traverses the same number of left edges and contributes a product of comparison-node signs times this common fixed phase. There are binom(n,i) paths.

The absolute coefficient reaches its bound precisely when all these products agree. Any swap of neighboring unlike steps (left/right versus right/left) compares two paths that share all signs except the two internal nodes of one diamond. Thus path agreement forces those signs equal. Conversely any paths with the same endpoint are connected by such swaps, so the diamond equalities suffice. At each layer of the route domain to i, possible positions are a consecutive interval; any two neighbors in it are the internal nodes of a diamond with both paths ending at i. Hence path agreement is exactly one flat strip of signs per layer. The active comparison nodes number (i+1)(n−i+1)−1: in left/right count coordinates they fill the rectangle from the apex to i, omitting the endpoint. There are n nonempty comparison layers, so the number of independent equalities is i(n−i). For agreement at every endpoint, every adjacent pair of comparison nodes on each layer occurs in some such diamond, giving the global characterization.

For covariance, products of two path monomials average to zero unless both paths visit exactly the same comparison nodes, since an unpaired fair sign has mean zero. Same endpoints then require the same path; neighboring endpoints can differ only at the final choice from their common last comparison node, giving a minus and binom(n−1,i) possibilities. Non-neighboring endpoints cannot share all comparison nodes. This also gives zero means for n≥1. These statements measure how exceptional a maximal Pascal response is in the freely assigned sign chamber, not how frequently the actual prime-2 wall sees such a chamber.
