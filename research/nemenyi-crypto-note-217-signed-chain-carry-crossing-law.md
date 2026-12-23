# Exact signed-chain carry crossing law

Second pass on [note 217 hypercube slicing](https://github.com/anthropics/crypto-notes/tree/main/notes/000217-hypercube-slicing-lower-bound), connecting its physical-edge language to Hardy's higher carry sensitivity.

Fix n variable coordinates and a mask with q initially one, p=n−q initially zero. Follow any maximal cube chain from this mask to its complement by flipping every coordinate exactly once. By reversal assume q≤p. For integer D≥2 mark the edges whose endpoints' ordinary Hamming weights straddle a positive multiple of D (i.e. lower weight ≡D−1 mod D). For D a power of two these are exactly the edges sensitive to the corresponding bit of weight. Put C=floor(p/D)−floor(q/D).

The maximum number M of marked edges on such a chain is:
- If C>0, M=C+2q.
- If C=0, both endpoints are in one integer block [l,l+D−1], l=D floor(q/D). Let r=min(q−l+1 if l>0, l+D−p if l+D≤n), with missing alternatives ∞. Then M=2 max(0,q−r+1).

This holds for all p,q,D, including D>n where M=0. It gives a lower bound M for any bank of affine hyperplanes whose normals all lie in the common orthant oriented along the mask chain and which slice every marked edge. For arbitrary monotone Boolean cuts in that orthant (not necessarily affine), M is the EXACT minimum.

Proof. A chain is any word of p upsteps and q downsteps in ordinary weight, starting q and ending p. Every such word is feasible, since sites of each kind can be used in any order. The net marked crossings equal C by telescoping floor(weight/D); hence their total is C+2b where b is the number of marked downsteps. If C>0, there is a marked edge within the monotone direct upward walk; use all q extra downsteps to bounce across that edge and back. This attains C+2q and no chain can exceed it.

If C=0, any marked crossing must leave the common block. To leave below requires at least q−l initial nonmarked downsteps before the first crossing below; to leave above requires at least l+D−1−p nonmarked downsteps after the last return from above. If a marked edge is ever visited, at least the smaller of these applicable numbers, r−1, downsteps are unmarked. Thus b≤max(0,q−r+1). If q≥r, visit the nearer boundary, spend all remaining extra step pairs bouncing there, and return to the endpoint; this attains the bound. If q<r no boundary can be reached and returned from. This proves exact M.

A monotone affine hyperplane slices a chain at most once, giving the lower bound. For a general monotone Boolean cut bank, view the cube as the directed order from the mask. Set h(v) to the maximum number of marked edges along any path from the bottom to v. This is nondecreasing, increases by at least one along every marked edge, and ranges from 0 to M because every path extends to a maximal chain. Thresholds h≥j, j=1..M, separate every marked edge. This gives exact optimal monotone Boolean cuts; it is NOT claimed for general affine cuts.

Examples: all-positive normal orientation gives q=0, cost floor(n/D), attained by parallel Hamming thresholds even as affine cuts. At even n=2q and D=2 the balanced orthant has M=n: bounce across the single nearest marked edge at every step. In particular at n=64,D=2, changing from all-positive to balanced orthant changes the necessary number of monotone affine planes from 32 to 64. More generally at q=p, the nearest boundary determines the exact number of initial/terminal unmarked flips lost.

Verification: exact path DP over (upsteps,downsteps) for all n=1..11,D=2..n+2,q≤n/2, 342 instances, zero discrepancies.

Three roots:
- [Mod-four signed triangle phase](https://github.com/eliottcassidy2000/math/commit/66cedfb78a4c29a4061a49a7a2f932bcee8ac6a4) already distinguishes carry sensitivity from ordinary parity.
- [Halting/Collatz primitive valuation directions](https://github.com/eliottcassidy2000/math/commit/a087ef80dcd3a71326d01bc934b4d52ff548dbc8) tracks named direction constraints, analogous to fixing a signed orthant rather than unsigned edge counts.
- [First-cycle Hilbert detector](https://github.com/eliottcassidy2000/math/commit/af760343b997ba027b350d4c345e28d4e87fd4e2) likewise separates first crossing from repeated local visits.
- [Hardy eight-mask higher carry coverage](https://github.com/eliottcassidy2000/math/commit/a48956645481ee1495f1f66c7c5c8ed4006bd2f5) varies masks; our different optimum is for a common orthant and contrasts sharply with that freedom.

No claim about optimal unrestricted affine hyperplane slicing.
