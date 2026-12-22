# The high-distance binary observer with a doubled neutral ground
Start with the [cyclic single-high model](https://github.com/eliottcassidy2000/math/blob/2d28f9c97da2b04347089ebbfe0aae5c26555ede/research/euler-gilbreath-single-high-binary-all-distances.md): K candidates, 2r>0 transition boundaries, and one read for each unordered pair of boundaries. In the literal line, the two endpoint boundaries are identified as ground, but an edge from ground to any other boundary has *two* distinct physical reads (a prefix and a suffix). Suppose the ground is neutral (does not separate opposite labels). Then the exact fixed budget remains

    rd + r max(0,d−2r+1)

through d=K, and higher distance is impossible. Relative to the simple query graph, the extra feasible distance is exactly one.

Every transition mark must have degree at least d, and there are only binom(2r,2) edges between transition marks, since the doubled star is based at a neutral mark. The same two incidence lower bounds therefore hold, and every transition mark has maximum degree K. Up to distance 2r−1 use the previous construction. For d>=2r, buy the transition clique and d−2r+1 complete neutral stars. Now each non-ground neutral offers one copy of a whole star and ground offers two. Their total supply is K−2r+1, exactly enough for the claimed range. For a cut arising from opposite labels, the arc contains between one and 2r−1 transition marks. The clique provides at least 2r−1 crossings, and each purchased star supplies at least one regardless of its center's side. Prices therefore attain the lower bound.

For the trusted-total Lucas fiber with K=2^k−1 slots, the colors alternate on the line, so the ground between its two end candidates is neutral. At d=K the optimum uses every available proper physical interval: (K−1)(K+2)/2. This improves the no-complementary-copy distance K−1 by exactly one, and is a statement about the latent high-slot model, not actual primes.
