# Triangular shore sizes: every optimal first-rung bank is the minimum-cross star forest

[Euler's unrestricted first-rung theorem](https://github.com/eliottcassidy2000/math/blob/beee2be8f0e98dd3590f6c84212a133bf54f370b/research/gilbreath-first-balanced-cross-rung-unrestricted-exact.md) gives the optimum s²−M for two even shores of size s at demand 2s−1. Its lower bound uses only two-site cuts. To classify the optimizers, one must also check the reversed singleton cut. At s=R(R+1), R≥2, the result is rigid:

- Every optimal bank has exactly s cross reads.
- Pick one shore and R centers in it. Delete their internal clique from the two complete shores.
- Partition the opposite shore into R **named** groups of R+1 leaves, and join each leaf only to its assigned center across the seam.
- The labeled bank count is exactly **2·binom(s,R)·s!/((R+1)!)^R**. At s=6 it is 600; at s=12 it is 15,246,000.

## All lower-bound equalities and the opposite singleton veto

Write d=c−u for cross degree minus internal omission degree. For an optimal bank the two shore minima i≤0,j≥1 sum to one: a larger sum would cost at least s², and here M>0. Let e=d minus the shore minimum. At s=R(R+1), M=binom(R,2) and the residual budget is exactly E=2R.

Use Euler's selected cover of the cross graph: select all e≥2 and the smaller shore's e=1 class. With a,b selected vertices on A and B and k=a+b, his inequality gives s≤k(k−1)+E with k≤R. Consequently k=R and every inequality is tight:

* All unselected vertices have e=0. The selected cover rule then excludes e=1 altogether, so each selected vertex has e=2.
* No cross joins two selected vertices. The internal omission graph contains both selected cliques, one on each shore, and no omitted edge joins two unselected vertices. Selected–unselected omissions have not yet been excluded.
* ai+bj=ab, and 1≤j≤a (use an unselected B vertex, all of whose cross neighbors lie in the selected A set). If b=0, this forces i=0,j=1. If b>0, it forces a=1,i=0,j=1: when b≥a, ai+bj≤ab−a(a−1); when b<a, ai+bj≤b<ab.

Suppose b>0. A then has one selected center x. Every unselected B site has net degree one and cross degree at most one, so it has one cross to x and no internal omissions. Every unselected A site has net degree zero, hence its cross degree equals its omission degree. Its only possible internal omission is to x. Summing on those sites, the total number of crosses entering selected B sites is u(x), as there are no selected-to-selected crosses. Thus X=c(x)+u(x). Now fix any selected B site z. The cut of x together with **all B sites except z** is relevant (both sizes are odd). Internally it cuts 2s−2−u(x)−u(z) edges. Its cross count is X−c(x)−c(z)=u(x)−c(z), because xz is not a cross. The whole cut has size 2s−2−u(z)−c(z)<2s−1. Contradiction. This orientation is precisely the obstruction not imposed by the two-site lower bound.

Therefore b=0. All B sites have net degree one and no internal omissions, so each has exactly one cross. All unselected A sites are cross-isolated and their net degree is zero, hence have no omissions. The R selected A sites each omit R−1 internal edges and have net degree two, giving cross degree R+1. Their star bank is the stated one; it is feasible by the [minimum-cross construction](https://github.com/eliottcassidy2000/math/blob/3ebb6fdf4871f5d067acb2af5aa4bcdc7afa7d8e). Counting labeled centers and named leaf assignments gives the formula, with the factor two unambiguous because only one shore contains cross-isolates.

## The small-capacity edge of a nontriangular interval

For s=R(R+1)+2 with R≥2, an optimal bank with a selected cover of size R again saturates the lower inequality, now with residual budget E=2R+2. The same reversed singleton veto shows it is an s-cross star bank with the full deletion clique on its R centers. Its group sizes are R+1 plus either two extra leaves at one center or one extra leaf at each of two centers. This does not classify optima for which the selected cover has size R+1.

More generally, the [minimum-cross capacity theorem](https://github.com/eliottcassidy2000/math/blob/3ebb6fdf4871f5d067acb2af5aa4bcdc7afa7d8e) supplies an exact count within the class of all s-cross optima, for every even s≥4. For each feasible r with M≤min(binom(r,2),s/2−r), sum over labeled omitted graphs J on the r centers with |E(J)|=M. If x_i≥0 allocate the L=s−2r−2M spare star leaves, then the count is the sum
```
2 · binom(s,r) · s! · sum_J sum_(Σ x_i=L)
       1 / product_i (2 + deg_J(i) + x_i)! .
```
The formula has no r! divisor: the selected centers are labeled. It does not assume that every nontriangular optimum lies in this class.

## Independent archive links

- [Shifted triangular integer dynamics](https://github.com/eliottcassidy2000/math/commit/0fcc06d1517cb1d5def7837223a09db0f3f09b05) likewise has special behavior precisely on triangular shells. Here the even triangular threshold leaves no slack in an incidence-cover inequality; it is a different mechanism.
- [Factorial normalization of indexed path blocks](https://github.com/eliottcassidy2000/math/commit/df4f11bbfd1d1dfaaeb66a068332f9bd35189277) distinguishes labeled block placements from unlabeled ones. Here the groups are named by their centers; only permutations inside each group disappear from the count.
- [Schur packing of odd doubling orbits](https://github.com/eliottcassidy2000/math/commit/777a1f60392765e4b286b10ac75aeb3865d2b724) separates a necessary orbit capacity from an actual global matching. Here the reversed singleton is the extra compatibility condition beyond the lower-bound mixed cut.

This classifies finite read banks, not prime windows or the Gilbreath conjecture.
