# Prescribed positive-hit exponents through two-thirds with no redundant Haar slot

December 10, 2026. [Euler's nested Egyptian clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796889794446189) realizes every hit exponent through \(1/2\) on a disjoint dyadic conductor cover. [Kaczynski's independent square](https://github.com/eliottcassidy2000/math/commit/69f2d4e424c4ca81cf1a589e47c20037e94d768c) achieves the entire interval through one, but the square is not needed for the cover itself. If we insist that **every slot is native to the disjoint cover**, the initial orders \(3,6\) give the remaining interval \((1/2,2/3]\). Two-thirds is the largest exponent attainable with this cover plus first-slot reciprocal dominance and with no order-two slot.

## A nested disjoint cover with any budget in the interval

Fix \(1/2<\sigma\le2/3\). Start with orders \(e_1=3,e_2=6\) and starts \(d_1=0,d_2=1\). After paying their reciprocals, the unused budget \(r=\sigma-1/2\) satisfies \(0<r\le1/6\). Given the previous order \(L\), choose
\[
e=L\bigl(\lfloor 1/(Lr)\rfloor+1\bigr)
\]
and subtract \(1/e\). Since \(1/r<e\le1/r+L\) and \(Lr\le1\), the new \(r\) satisfies \(0<r\le1/e\). Orders are nested multiples, at least doubling, and the residual budget tends to zero. In particular the total reciprocal mass is exactly \(\sigma\), and the tail after each slot costs at most its reciprocal (also for the first slot, since \(\sigma\le2/3\)).

For each new order, take as start the least nonnegative uncovered address. Before slot \(j\), the preceding progressions cover at most \((T+1)\sigma+(j-1)\) addresses in \([0,T]\). With \(T=3(j-1)\) this is strictly below \(T+1\), so \(d_j\le3(j-1)<e_j\). The new progression is disjoint from each previous one because the latter orders divide \(e_j\) and its first address was uncovered. Choosing the least uncovered address ensures all nonnegative addresses eventually occur.

Form the series with coefficients \(2^{d_i}\); leave the first two input variables unthinned and replace every later \(x_i\) by \(q_i x_i\) for distinct auxiliary primes \(q_i>3\). This does not affect the dyadic cover.

## No local obstruction

At 2, a unit times a Haar \(e\)-th power with \(e\ge3\) has Fourier coefficient zero at conductors \(1\bmod e\). Indeed on an odd-input unit class the high conductor vanishes past \(v_2(e)+2\) by the unit power image; at conductor \(ek+1\), lower input valuations are above that threshold (\(e+1>v_2(e)+2\)), while input valuation \(k\) contributes the negative sign at conductor one and the deeper tail contributes equal positive mass. Thus a shifted slot kills precisely the conductor schedule needed here, regardless of any additional zeros. The exact cover gives Haar in the limit at 2; finite heads suffice for each fixed dyadic modulus.

At 3, use \(x_1=1\) initially. Any eight of the other slots, restricted to \(0,1\), have unit coefficients mod 9, so their subset sums fill \(\mathbb Z/9\): adjoining \(\{0,c\}\) for a unit \(c\) grows any proper subset until the entire cyclic group is filled. Once the target is matched mod 9, the first cube on \(1+3\mathbb Z_3\) has image \(1+9\mathbb Z_3\), so it corrects the full tail.

At every odd prime \(q\ne3\), the first cube at input 1 has unit derivative. Infinitely many other slots have unit coefficient (at most one thinned leaf can acquire \(q\)), and binary choices cover the residue field by the same growth argument. The regular first slot lifts. CRT gives every finite modulus and a finite-support witness for each residue. By the [same prime-by-prime finite Fourier contraction](https://github.com/eliottcassidy2000/math/commit/6476dd25cbbd09d82fd47a7804bd69476390df1a), the finite source laws in fact converge to Haar at every fixed modulus: for each odd prime-power conductor, each additional unit leaf supplies two distinct phases of probability bounded below uniformly in the leaf.

## Exact positive distinct-hit exponent

A thinned leaf with largest allowed input \(B\ge1\) has at most \(2B\le X^{1/e_i}\) choices, since \(q_i\ge5\); an inactive leaf has one. Thus the positive tuple count is \(O(X^\sigma)\), allowing the two unthinned constant factors. On any finite head the reciprocal exponents satisfy the [first-differing-slot dominance](positive_power_sum_distinct_hits_dominant_slot_bound_20261210.md); distinct hits have exponent equal to the head's reciprocal sum, also when each input lies in a prescribed fixed residue class. Choose the residue classes from a finite-support local witness and fix any of its slots outside the head. As the head grows, this proves exact distinct-hit exponent \(\sigma\) in every fixed residue class.

Together with the existing disjoint-cover construction through \(1/2\), this gives the full native interval \((0,2/3]\) under reciprocal dominance. The endpoint for this **method** follows from \(\sigma\le2/e_1\le2/3\) when all native orders are at least three; it is not an impossibility theorem for other designs or collision arguments.
