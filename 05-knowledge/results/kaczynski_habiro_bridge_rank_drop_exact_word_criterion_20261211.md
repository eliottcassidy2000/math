# Exactly when the graded Tor bridge loses a direction

[Gauss's bridge kernel](https://github.com/eliottcassidy2000/math/commit/32d5409e74fab2cd4e4246130c73caaf7521f913) reduces the rank of the n(-1)^n coefficient, at each nontrivial phase character, to a tridiagonal eigenvalue test. The test can be eliminated: the missing direction has an exact word criterion in the recurrent slot multiplicities. This is a finite toric result, not an analytic Habiro one.

Write c_1,...,c_m for the positive multiplicities C_j in their HJ order. The bridge has a one-dimensional nullspace exactly in these cases:

* All c_i are one and m is even.
* Otherwise every c_i is one or two, there are an odd number of initial ones and an odd number of terminal ones, and the number of ones between each successive pair of twos is even.

Every other word gives a nonsingular bridge. In particular a single multiplicity 3 or higher guarantees that all m-1 run directions survive. When the bridge is singular its primitive null vector has entries only in {-1,0,1}. The criterion is independent of the nontrivial phase character, as long as the phase group is nontrivial. For instance (1,2,2,1) loses one direction, whereas (1,2,1,2,1) does not.

## Transfer proof

Gauss's inverse Green matrix is the path Dirichlet matrix L with diagonal 1/c_j+1/c_(j+1), off-diagonals -1/c_(j+1). Its eigenvalue 2 is the missing direction. For Dirichlet endpoint values u_0=u_m=0, put f_j=(u_j-u_(j-1))/c_j. The eigenvalue equation is f_(j+1)=f_j-2u_j. Starting with u_0=0 and f_1=1, one can propagate one edge per update by

    f <- f - 2u;   u <- u + c f.

The update at the left endpoint leaves the starting f unchanged; after all m steps the right endpoint is the final u. Each transfer is unimodular, so it makes sense to take the projective ratio y=2u/f-1, with the point at infinity allowed. The update becomes

    y <- F_a(y) = a-1/y,     a=2(c-1).

Thus the criterion is exactly that the word in nonnegative even a returns -1 to -1.

The identities F_0^2=identity and F_a F_0 F_b=F_(a+b) hold on the projective line, with ordinary composition. Cancel pairs of zeros, then absorb each remaining interior zero into its two positive neighbors. The resulting word has only positive even entries in the middle and at most one zero at each end. Positive even entries never disappear; if an interior zero joined two of them the merged entry is at least four. If none were positive, the return condition is just even length.

Otherwise the leading zero is necessary: without it the first positive even entry sends -1 to at least 3. Every later positive even entry maps (1,infinity) into itself. A trailing zero maps this interval into (-1,0), not to -1. With a leading zero the input to the positive word is 1; its entries preserve 1 exactly when they are 2, and any larger entry sends it into (1,infinity) permanently until the trailing zero. So a return needs both end zeros and every surviving positive entry equal to 2. This disallows every interior merge, yields the stated parity criterion, and proves sufficiency.

The null vector comes from the same integer recurrence. In a singular word the state alternates only among (0,+/-1),(1,1),(-1,-1): an admissible c=1 takes a zero state to an equal-coordinate state or vice versa; c=2 only acts in an equal-coordinate state and flips both signs. Thus all u entries are 0 or +/-1, with u_1=1. Since a Dirichlet eigenvector is uniquely determined by its first coordinate, this is the primitive null vector.

Any word of multiplicities in the theorem with m>=2 can be realized with any prescribed phase index g>=2: place the active HJ indices at 1,1+g,...,1+(m-1)g, put coefficient 2 at the inactive indices, coefficients c_i+2 at the interior active indices, and use c_i+1 at the two ends. The negative continued fraction gives coprime d,q, and the active spacings have gcd g. The rank criterion therefore describes actual phase obstructions, not only abstract path sandwiches.

A direct integer recurrence checked the word criterion on all 87,380 words of length at most eight over {1,2,3,4}. The transfer proof covers all positive integer multiplicities and lengths.

Archive cross-checks: [Cooper s7's weight-one congruence](https://github.com/eliottcassidy2000/math/commit/ca24324f176c11ee178a2c0709325394ebfe7a1e) suggested replacing a matrix test by a scalar lower-weight return; the [mod-eight tribonacci trace recurrence](https://github.com/eliottcassidy2000/math/commit/ec73d3ff5fa0332072506a165fa0375d50ddf097) suggested isolating the exact finite-period state; the [cyclic parentheses winding proof](https://github.com/eliottcassidy2000/math/commit/4e8962dfbaf4d7924ec8a5fd7679b1cd1cb4ebed) suggested distinguishing local cancellations from end marks.
