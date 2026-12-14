# The two smallest sheets determine the first fractional collision

**PROVED in the mixed-prime padded cycle model.** For any bank of at least two distinct sheet primes, let p<q be the two smallest. The first nonintegral normalized minimum degree is p+q+1/2. The discrepancy is unique up to sign, and all other sheet axes are binary alternating factors. A one-sheet bank has integral normalized costs. In particular there is no separation requirement on p,q, and the other sheet primes need not exceed the cost.

Inputs: the [bounded-core prefix norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md) and the [separated-pair footprint and calculation](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md). The new ingredient is a pointwise bound that uses all lines together, not only the total mass of a high slice.

## A cell cannot outweigh the whole normalized block

Use the notation A_b for the integer array of a prime-free block b after stripping binary factors, and let s be its number of axes. Its cost is at least b·2^(-s)||A_b||_1. Choose any coordinate a with weight w. Split each coordinate into the singleton {a_i} and its complement. The resulting 2^s disjoint boxes have signed sums ±w: replacing any singleton by its complement negates the sum, by the zero-line equations. Thus the cost is at least b|w|. In particular two simultaneous high coordinates for primes u,v force block cost at least buv. No claim about the signs of individual cells in a box is needed.

## Reduce every affordable larger high axis

Write K=p+q+1/2. We have K<2q≤pq and q²>K. If a block has any high direction with prime ≥q, take its largest high prime r and strip every binary axis. The slice cutoff from the prefix norm gives b=1 and only exponent 2 on the high part of the r-axis (because 2r>K and r²>K). Its slice A₂ has no high coordinate on any other axis, since r·p>K by the cell bound. It must therefore be cB for the unit alternating binary checkerboard B on those axes, where c is a nonzero multiple of r. The same bound gives |c|≤K<2r, so |c|=r.

The r-prefix bill alone is r+2^(-(s−1))||A₀||₁, since the two successive outgoing prefixes are A₀ and −A₂. If r>q then K−r<p: consecutive primes q,r here are odd and differ by at least two. The box bound on A₀ itself forces A₀ binary in all other axes. The middle slice is −A₀−A₂. Hence this whole block has only one high direction and costs an integer. The same integral conclusion holds for a block with no high prime ≥q, or for any block with b≥2. For one high direction the norm reduces to an integer sum of absolute integer prefixes multiplied by b, because binary axes contribute just the cell magnitude.

## At equality

Only b=1 and r=q can now contribute a fractional cost; all axes above q factor out. Orient A₂=(q,−q,0,…). In the p-axis, A₀ must have a high cell to give a fractional cost at all. Its positive mass is an integer ≥p and the q-prefix budget forces it to be exactly p. Consequently A₀=(x,y,z), where |z|=p, x+y=−z and x,y have the same weak sign. All higher p-exponents are excluded by their divisibility. The q-prefix bill is p+q.

The only extra padding can occur at the middle p-site of q-columns zero and one. In column zero it adds |x|/2; in column one it adds max(x,0)/2, since the p-prefix norm there is q+x+p while the q-prefix norm there is q+|y|. Column two is binary and adds nothing. Thus the excess is (|x|+max(x,0))/2, whose first nonzero value is 1/2, attained only at x=−1. It gives z=p, y=1−p and the oriented array

    −1      1−q       q
    1−p     p+q−1    −q
    p       −p        0

No second block can fit at this cost. Global sign exchanges the two inputs, and reintroducing the forced alternating factors preserves the normalized norm. For a hostile close-prime test, exact two-axis enumeration at (p,q)=(2,3),(3,5),(5,7),(11,13) gives respectively 5.5, 8.5, 12.5, 24.5, with two orientations at each.

## Next denominator

For a bank with three or more sheet primes and smallest three p<q<r, no genuine quarter can occur below r+q. At a budget K'<r+q<2r≤pr, select the largest high prime u≥r, if any. The same reduction applies, with b=1, A₂=±uB and normalized absolute mass of A₀ at most K'−u<q. By the pointwise bound A₀ has at most one high direction, p. Reinsert A₁ and at most two directions remain after alternating factors. Thus every block has cost in (1/2)Z below r+q. The [three-sheet quarter witness](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md) confirms eventual quarters, not equality at this lower bound.

Archive transfer: [the profinite collision card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-profinite-anchor-collision-moment-spectrum.md) separates shallow collision size from deep single-prime tails. Here the analogous distinction is exact but deterministic: a large slice can be affordable by itself, while a single cell high on two axes is charged their product, via all complementary boxes. This is a result about the cycle model, not a solution of an Erdős problem.

### A stronger raw-mass bound for quarters

In fact no genuine quarter occurs below min(2r, r+q+p/2), by charging a high slice and its cancellation separately. Set a budget K' below that minimum and consider a block with a high prime u≥r, taking u largest. The same exterior slice reduction gives b=1 and A₂=±uB; for A₀ the normalized raw mass budget is K'−u<q+p/2<pq. Thus no cell of A₀ is high on two axes. If A₀ uses two high axes t<v, partition it into the sites high on v, the sites high on t, and the rest. The first set has normalized mass at least v/2 and the second at least t/2, by the single-slice support bound. For the cancellation charge we need only one high v-level. Indeed v²≥q²>q+p/2>K'−u, so exponent ≥3 is excluded by the raw-mass slice bound. Its cancellation is on low-v, low-t sites, hence in the third set. This charges another v/2. The resulting budget is at least v+t/2≥q+p/2, contradiction. Thus A₀ uses at most one high axis, and the whole block has half-integer cost. For (2,3,5) this moves the lower bound from 8 to 9; the 47/4 witness is still only an upper bound.

Independent contemporary comparison: [the all-banks first half-degree proof](https://github.com/eliottcassidy2000/math/blob/5d8295a31f6a61da88decb1abd6cbee5a6e0e22a/research/mixed_prime_first_fraction_universal_two_smallest_sheets_20261214.md) also obtains the integer overpartition census. The raw-mass bound above addresses the next denominator rather than that census.
