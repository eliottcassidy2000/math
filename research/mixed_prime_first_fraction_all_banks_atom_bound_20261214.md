# The first fractional mixed-prime collision, for every bank

Let S be a finite bank of distinct sheet primes, with smallest two p<q, and normalize padded degree by H=2^(|S|−1)∏S. The first nonintegral normalized degree is **p+q+1/2**. There is exactly one signed discrepancy at this degree up to reversing sign. Its sole nonzero prime-free block is b=1; rows are p-exponents and columns q-exponents, and every further axis is an alternating binary factor:

    −1     1−q       q
    1−p    p+q−1    −q
     p     −p        0

This removes the separation hypothesis from the [two-sheet theorem](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md) and makes the conclusion independent of all further primes, even ones below p+q+1/2. A one-sheet bank has only integral costs by the [overpartition bijection](https://github.com/eliottcassidy2000/math/blob/9c38a4531f38e025335ef02cdaf79b1b3edd2518/research/mixed_prime_collision_overpartition_bijection_20261214.md). This concerns minimum actual degree for a signed discrepancy, not the number of pairs with that discrepancy.

## The atom bound, and which axes can couple

Use the [exact block and prefix norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md), retaining all t=|S| axes if desired. A normalized b-block A has zero line sums. Write L(A)=2^(−t) Σ|A| for its raw normalized mass, so its padded cost is at least bL(A). At a coordinate e, the entry is divisible by ∏s^(max(e_s−1,0)). Call an axis high if its support meets exponent ≥2.

**Atom bound.** For a zero-line array in k axes, 2^(−k)Σ|A|≥|A(e)| for each site e. Partition sites by the subset J of coordinates in which they differ from e. The signed sum on each piece is (−1)^|J| A(e), by successively replacing the fixed coordinate by the sum over its complement. Each piece therefore contributes at least |A(e)| to the absolute sum. This also holds on a slice, in k−1 axes.

A useful general consequence is that a block with two high axes s<r costs at least b(s+r). To prove this, suppose the block has reduced cost (dividing by b) <s+r<2r. Its only possible high r-slice is at exponent two, since an entry at exponent ≥3 costs at least r². An entry high in r and any other axis costs at least twice r, also forbidden. Thus the nonzero slice A₂ lies on binary levels of every other axis. Cancellation and divisibility force a scalar alternating cube with coefficient of magnitude r: the one-axis r prefix cost for the whole block is exactly
`2^(−(t−1))(Σ|A₀|+Σ|A₂|)`.
The bound <2r forbids coefficient magnitude 2r or more. If s is high anywhere, it is high in A₀ (because A₁=−A₀−A₂), and the slice atom bound charges at least s there. This contradicts the budget. A block with at most one high axis has integral reduced cost: strip all binary alternating axes, and the remaining one-axis norm is the sum of integral absolute prefixes. In particular a quarter denominator, as in the [three-axis example](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md), requires three high axes in one block and cannot occur below q+r for the three smallest bank primes p<q<r.

## First fractional cost and equality

Set K=p+q+1/2<2q. For b≥2 a high q-or-larger axis is unaffordable, so such blocks contribute integers. In b=1, if an axis r>q is high with any other high axis s, the two-axis charge is at least r+s≥q+1+p>K. A block with high r>q therefore again contributes only an integer. It suffices to keep the p and q axes, and both must be high.

The q exponent is at most two. The high slice is binary in the p axis (a joint high entry costs pq≥2q). The q-prefix budget <2q makes its only possible amplitude q, so orient it as (q,−q,0,…). Call the first q-column A₀. The q-prefix cost is q+Σ|A₀|/2. The atom bound gives Σ|A₀|/2≥p, since A₀ must be high in p. All reduced two-axis costs are half-integral: each axis's sitewise cost is congruent to the entry modulo 2, so the sum of the maxima is even and the denominator before reduction is four. Consequently K is a lower bound on the first fraction.

At equality no other block fits: the b=1 block already costs at least K. The first column has positive mass p exactly. It has entries (x,y,z) at p-exponents 0,1,2 only, with |z|=p, x+y=−z, and x,y of the same weak sign. The middle q-column is (−q−x,q−y,−z). Since |x|,|y|≤p<q, direct prefix comparison gives extra cost |x|/2 at the middle site of column zero and max(x,0)/2 at that of column one, and nowhere else. For example, at the latter site the p cost is q+x+p while the q cost is q+|y|. The extra cost is 1/2 exactly when x=−1, which forces z=p, y=1−p. This gives both existence and uniqueness. An exact check of the first-column calculation for all 36 pairs of primes at most 23 gives the same sole triple after the orientation is fixed; the argument does not rely on that finite check.

## Archive connection and scope

The [unequal-depth Hensel lattice card](https://github.com/eliottcassidy2000/math/blob/76905bc87fe2f589f7c1748a8d88873b34c99b00/01-canon/theorems/THM-3446-weighted-depth-commuting-hensel-lattice-action.md) isolates first carries before paying for interaction. Here the analogous isolation is exact in an absolute-sum norm via the complement partition. Dropping the per-coordinate line-sum hypotheses invalidates it: a single nonzero atom has normalized mass only 2^(−k) times its value. Without that charge the argument cannot discard additional sheets. The [overpartition generating product](https://lovejoy.perso.math.cnrs.fr/overpartitions-RAMA.pdf#page=1) belongs to the one-direction regime; the theorem above locates the first nonintegral degree, not necessarily the first change in an integer coefficient. None of these proxy statements implies an asymptotic book gap.
