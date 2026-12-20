# Several quadratic blocks can need a quartic Pascal bank

[The short quadratic bank](https://github.com/eliottcassidy2000/math/blob/7f4ea45ce1e3b69896384505a4e06a52c9518de8/research/lagrange-gilbreath-dyadic-burst-sharp-short-bank-quadratic-credit.md) minimizes one aligned block with 49 columns on six low address bits. [Cauchy's loss curve](https://github.com/eliottcassidy2000/math/blob/be5824da5001e823a5bd392a18920988edf67021/research/cauchy-gilbreath-pascal-bank-exact-short-budget-loss-curve.md) prices missing monomials for one target. When a **shared flip** must minimize several blocks, its sign can need higher degree even though no individual block does. The following result assumes an odd number b of aligned quadratic blocks, every low fiber imbalanced, and a common magnitude W for all the individual fiber imbalances.

## Sharp common-bank threshold

The optimal shared flip at each low address is the majority of the b individual preferred flips. Those flips are quadratic by the single-block sign lemma. Put e=2^floor(log₂ b) and D=min(k,2e) for k low bits. The first
`1 + 2^k − 2^(k−D)`
Pascal columns are sufficient for the exact shared minimum and universally necessary.

Indeed the algebraic degree of majority on b odd inputs is e. The coefficient of a monomial on j inputs is zero for j<(b+1)/2, and otherwise is binom(j−1,(b−1)/2) mod 2 by alternating the binomial sum in characteristic two. At j=e it is one. For j>e write j−1=e+u, with u≤b−1−e<(b−1)/2<e; Lucas excludes it. Substitution of quadratic preferred flips gives degree ≤D. The first bank containing every monomial of degree ≤D ends at the mask on the D highest bits.

For sharpness, let r=ceil(D/2)≤e. Restrict b−r majority inputs to constants so the coefficient on the remaining r variables is nonzero. Such a restriction exists: the derivative with respect to those r variables is a nonzero Boolean polynomial, since the original majority has a monomial of degree e containing them. Substitute r nonempty monomials on disjoint groups of one or two of the top D bits, using each bit. Their full product occurs with coefficient one. Realize each vote by a block depending only on x, so each has constant fibers of the same size and the same imbalance magnitude. The majority is the unique minimizing flip at each address, and it has the largest degree-D mask. Any bank omitting that monomial fails on this family.

## Exactly one missing quartic: three blocks on six low bits

For b=3 and k=6, the threshold is **61**, although each separate block needs at most 49. At t=60 the exact worst extra live count over the full shared minimum is **4W**. Split the low-address cube into the four faces obtained by fixing the two lowest bits. The bank condition is even parity of the flip on each face: this is equivalent to removing masks 60 through 63, by the invertibility of the two-bit zeta transform on face parities. On an even-majority face there is no loss. On an odd-majority face some address has nonunanimous votes; otherwise the majority there equals a quadratic vote and has even parity. Flip at just one nonunanimous address to repair the face at cost exactly W. So the excess is W times the number of odd-majority faces. Take the three votes U,V,0 for disjoint two-bit monomials on the top four bits. The majority UV is odd on all four faces, attaining 4W. For W=4 this is exactly 16 extra live sites.

The common magnitude and absence of balanced fibers are hypotheses of the majority reduction. With unequal magnitudes or balanced fibers the preference is a weighted threshold with ties, and the degree calculation need not carry over. This concerns shared parity credit on already binary blocks, not safe append heights or unconditional prime renewal.
