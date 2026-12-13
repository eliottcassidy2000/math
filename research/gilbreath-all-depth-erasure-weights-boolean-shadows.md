# Every punctured parity erasure weight is a weighted Boolean up-set

The [three-branch puncture](https://github.com/eliottcassidy2000/math/commit/b21565a6cd28d077a618945198da878f3d83a2b8) and [projection/kernel transfer](https://github.com/eliottcassidy2000/math/commit/73fbe463a0a6f66120c99b6baee17f0540b6aa67) describe the parity code at arbitrary cut d. One can now eliminate the optimization over pairs of linear subspaces. Put
```
B_d={0,1,…,d−1}, ordered by bitwise submask inclusion.
```
Then the minimum number of erased cells hiding r independent source directions is exactly
```
 min { Σ_(m in U) 2^popcount(m) : U is an up-set in B_d, |U|=r }.
```
An explicit optimal erasure mask takes all endpoint words with activity mask in a minimizing U. This formula also works for any Boolean down-set in place of B_d, with its size replacing the dimension. It classifies an optimum size, not all minimizing support shapes, and says nothing about integer comparison values.

## Put the punctured tensor on a lower grid

The code's generalized weights do not change when extending scalars from F₂ to F₄: for each surviving set of coordinates, the dimension of the subspace zero on it is the code dimension minus its column rank, and ranks do not change. Over F₄ the three projective columns of one ternary factor can be taken, up to nonzero column scales and invertible row change, to evaluations at three points 0,1,ω of degree-at-most-one polynomials; send the inactive point to 0. Explicitly choose images of two independent columns as (1,0) and (u,u), where u=ω/(1+ω). Their sum has projective slope ω. Tensoring preserves these equivalences and puncturing preserves the support weights.

Index the grid points by a∈{0,1,2}^n and retain D={a: the mask of coordinates with a_i>0 belongs to B_d}. This is a coordinatewise lower set. The multiaffine monomials supported on Boolean masks in B_d give the evaluation code: any other multiaffine monomial vanishes on D, because no retained point activates all of its variables. Those retained monomials are independent, as evaluation on the points with indices in {0,1}^n∩D is triangular by submask inclusion.

## Exact footprint argument

Choose a row-echelon basis of an r-dimensional polynomial subspace with distinct leading masks A⊆B_d. The [grid footprint method](https://arxiv.org/abs/1706.02114) bounds its union of supports below by the size of the coordinatewise upper shadow of A inside D. Briefly, every monomial index outside D is a leading term of a vanishing polynomial: take in each factor the product over the earlier grid coordinates up to that index, and multiply. Also, each multiple of each leading basis monomial is a leading monomial of the ideal for the common zero set. The quotient dimension is the number of common zeros, since evaluation on D identifies its function algebra with a product of copies of F₄, and the generated ideal occupies exactly the coordinates where at least one basis polynomial is nonzero. Counting remaining monomials proves the bound.

The shadow consists of exactly those grid points whose activity mask contains some member of A. The same shadow is attained as the union of supports of the actual monomials with those masks: the inactive coordinate is zero and both active coordinates are nonzero. Finally if A is not upward closed within B_d, replace a member by a missing proper superset in B_d. This cannot enlarge the shadow and strictly increases the sum of the cardinalities of the chosen masks, so it stops at an up-set U of size r. Its shadow within D is exactly the points with active mask in U, and mask m has 2^popcount(m) such points. This proves the exact formula with a direct optimal mask.

For instance at depth 13, the two cheapest directions cannot erase fewer than twelve cells; a minimizing up-set is the two masks 7 and 12, with weights 8 and 4. At depth B+1, the isolated maximal mask B has weight two; a second direction already costs a full dyadic minimum B. On a full dyadic cube the formula agrees with the [known generalized weight spectrum](https://github.com/eliottcassidy2000/math/commit/f78703745df793e6c019208b83f02148d0eddb0e).
