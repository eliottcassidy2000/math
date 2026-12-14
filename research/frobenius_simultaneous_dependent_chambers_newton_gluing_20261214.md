# A dependent multichart example: exact Newton gluing beyond pairwise Frobenius repairs

Let R=Z[x], with the standard coordinate-power lifts ψ_p(x)=x^p, and work inside R^(m+1). Give the ordered charts k=0,…,m the outputs f_k=kx. Let B be the smallest R-subalgebra containing the common diagonal and the output tuple f that is stable under all coordinatewise divided Frobenius operations δ_p. This is a test for simultaneous generation, not a description of all sign chambers of an absolute-difference triangle.

Then **B is free over R on the tuples**
`u_j(k)=binom(k,j)x^j, 0≤j≤m.`
Equivalently a chart tuple g is in B iff its j-th forward difference at chart zero is divisible by x^j for every j. This is a genuinely simultaneous condition, not the exact pairwise overlap test repeated for all pairs.

## Integral proof

The virtual multiset of chart k is k copies of x. Thus its j-th elementary coordinate is binom(k,j)x^j. The [integral divided-Frobenius triangular formula](https://github.com/eliottcassidy2000/math/blob/16f44f7a8105bae15ecd1733988075a3006ffb59/research/rule90_integral_virtual_multiset_lambda_overlap_20261214.md) applies coordinate by coordinate with the same integral polynomial on all charts. Starting from u_1=f, for any j>1 take a prime divisor p of j, and solve for u_j using the coefficient ±1 in δ_p(u_(j/p)); lower coordinates have already been obtained. Therefore B contains the displayed span.

Conversely any integer-valued polynomial H(k) of degree D has an integral expansion in binom(k,t), with coefficients its finite differences at zero; restricting to these charts kills the terms t>m. Products u_i u_j are x^(i+j) times an integer-valued polynomial of degree i+j. Also δ_p(u_j) is x^(pj) times the integer-valued polynomial (binom(k,j)−binom(k,j)^p)/p of degree at most pj. In either case the Newton expansion has nonnegative powers of x after reintroducing the displayed factors x^t, so these operations stay in the span. The δ sum and product identities extend this to its R-linear combinations; δ_p of a diagonal element stays diagonal. This gives equality. The integer Pascal evaluation matrix is triangular with unit diagonal, so applying its inverse gives the exact forward-difference membership test.

## Pairwise gluing misses a growing mixed term

The exact pair repair for k and l is the [divisor ideal](https://github.com/eliottcassidy2000/math/blob/a924ab4b8f6fd68f1ec9b352b41ade694c60d8ea/research/rule90_fold_minimal_lambda_seam_and_order_generator_20261214.md) for (k−l)x. In particular over Q every such pair merely has to agree mod x. Let C be the ring defined by all the pair tests. After tensoring with Q, its basis consists of the constant tuple and x binom(k,j) for every 1≤j≤m. Therefore
`(C/B)⊗Q ≅ ⊕_(j=2)^m Q[x]/(x^(j−1))`
as a Q[x]-module. The missing module has x-adic length m(m−1)/2. One can retain every exact pairwise comparison and still lose arbitrarily many higher Newton coefficients, even away from the vertical primes. This is different from a denominator error in applying an individual Frobenius lift.

The smallest example is three charts 0,x,2x. The tuple (0,0,2x) passes all integral pair conditions: adjacent differences are divisible by x and the end difference lies in (2x,x²). But its second chart difference is 2x, not divisible by x². The new missing direction is the second difference at the joint corner; knowing every pair's allowed ideal cannot tell you that it vanished to second order.

Archive links: [fixed ordered-fold seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/minimal-frobenius-fold-seam-and-rule90-order-generator.md), [marked Witt rather than scalar ghosts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/2026-12-14-witt-ghosts-and-vertex-marks.md), and [a common borrow cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-terminal-cut-common-borrow-register.md). Here the chart index is an actual ordered coordinate, so its finite differences specify exactly the extra mixed information. Generic dependent sign chambers and global descent remain open.
