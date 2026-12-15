# Every interval separator chart attains Boolean degree by coordinate reads

**Theorem.** Let F decide whether each member of an arbitrary finite family of intervals of an ordered tape contains a 1. The worst-case adaptive parity-read depth and the ordinary coordinate-read depth both equal the multilinear Boolean degree of F over F₂. No bounded number of clauses, common core, or computational search for the first query is required. For coordinate costs w_i>0, the same holds with weighted degree; even parity reads priced at the maximum weight of a queried coordinate cannot improve it.

This extends [Neményi's common-core and eight prime charts](https://github.com/eliottcassidy2000/math/blob/844c2c2b700b596d0dfae80073486c66f0730e97/research/nemenyi_gilbreath_adaptive_xor_degree_sharp_through_fifteen_million.md) and uses [Shannon's degree lower bound](https://github.com/eliottcassidy2000/math/blob/ac50d76de309d3270c82750c98dfb12ade5f3d61/research/gilbreath_wall_adaptive_xor_degree_by_odd_interval_paths_20261215.md). It applies to *all* supplied-cap/parity Gilbreath interval charts of this form. It does not supply the cap or prove a wall claim for new prime orders.

## Choose the last cell of the first interval

Discard every clause containing another clause. Take the interval with smallest right endpoint, let x be that endpoint (inclusive), and query x. Every remaining clause that avoids x lies entirely to its right: it ends strictly later, and cannot cross x without containing it.

Write F_0 and F_1 for the branches. F_1 depends only on coordinates strictly right of x. In F_0, setting **all coordinates strictly left of x to zero** gives the zero function, because the first interval is now empty of 1s. Consequently every nonzero monomial of F_0 contains a left coordinate: the uniqueness of multilinear representation allows no surviving right-only terms. Thus the monomial supports of F_0 and F_1 are disjoint, even if their degrees agree. The exact identity over F₂ is

    F = F_0 + x(F_0 + F_1).

For a nonterminal instance, at least one branch is nonzero, and the x-containing terms cannot cancel against F_0. Therefore

    deg_w F = w_x + max(deg_w F_0, deg_w F_1),

with deg(0) = −∞ in the polynomial formula. In the query recurrence terminal functions cost zero, and treating deg(0) as 0 in that recurrence changes nothing since a nonterminal interval chart has a nonzero 1-branch. After deleting x from the coordinate order, both residual clause families are again intervals. Empty or absent clauses give terminal functions; otherwise repeat the same rule. Induction gives the weighted degree as a worst-case upper bound, attained by a coordinate tree.

For the lower bound, multiply the affine indicators for the answers along each accepting root-to-leaf path of a parity tree and sum the products over F₂. Each affine indicator has weighted degree at most the price of its query; products followed by multilinear reduction cannot raise the weight above the sum of the prices. Therefore no parity tree costs less in its worst case.

## Where adaptivity saves reads

For unit costs, an oblivious XOR bank requires exactly as many reads as there are essential coordinates. A nonzero vector in the kernel would make translation by that vector a symmetry. For a monotone function this makes every coordinate in its support inessential: fix all outside coordinates, compare the all-zero and all-one assignments on the support, and use monotonicity. Conversely one may simply read every essential coordinate. Each coordinate in a minimal interval is essential: make it the only 1 in that interval and set all sites outside the interval to 1. Every other minimal interval has a site outside it, so this single 1 changes the answer. The exact adaptive savings are therefore |union of minimal intervals| minus degree. This works for parity reads, not for exact integer count queries, which return a different alphabet.

A direct proof of the previously observed common-coordinate property also follows: the chosen endpoint x is in every maximum-degree monomial, even for arbitrary strictly positive coordinate costs. The two branches put the surviving terms on opposite sides of the first clause, so a top-degree cancellation across the decision cannot occur. This is why the computational search observed a common coordinate even when there was no point common to all the intervals.

## Three archive comparisons

- [Named Zeckendorf wraps](https://github.com/eliottcassidy2000/math/commit/e655a6867bc6ac66f9df8642d87906df2296c4da): a marked boundary tells which information can be read without restoring the surrounding tape.
- [Extra ternary Paley permanent digit](https://github.com/eliottcassidy2000/math/commit/a08e3cdb49aa50e38e633b11ab654deb7ce5586a): the right leading datum is not determined by a superficial count of surviving terms; one needs the actual cancellation mechanism.
- [Smith staircases and irrationality exponent](https://github.com/eliottcassidy2000/math/commit/02d454e1a4622f6553476d47c4fff5247695ec0a): boundary choices reveal a complexity parameter, but the parameters are different (read depth versus arithmetic precision).
