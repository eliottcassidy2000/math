# Every Σ⁰₂ equivalence relation occurs at fixed ordinary automorphism-tower height ω

Heraclitus's [two-seed FIN reduction](https://github.com/eliottcassidy2000/math/blob/b6a8cef68cc656930cfcac09b69e70faa080cbc8/research/heraclitus-frobenius-tower-limit-isomorphism-bounded-height-difference.md) uses complete limits with the same height and finite coordinate projections. The stronger statement is a uniform *classification* reduction: given any Σ⁰₂ equivalence relation E on N, compute a locally finite seed G_x from x such that all towers first complete at ω and their complete limits satisfy L_x≅L_y iff x E y. This is computable reducibility of equivalence relations, not merely many-one hardness of deciding a pair (compare [Fokina, Friedman and Nies's terminology](https://www.dmg.tuwien.ac.at/fokina/papers/sigmaThreeComplete.pdf)). The reduction acts on indices for the **computable seeds**, not on presentations of the limits.

## A finite weighted sieve

Write x E y iff there is a witness w such that R(x,y,w,t) holds for every t, with decidable R. Encode one candidate edge (x,y,w) for each x<y and w by a distinct positive integer c, its weight. A code can be decoded effectively. At stage s≥1 insert all edges of weight at most s whose candidate passes every test t≤s. These form a finite weighted graph; every other vertex is isolated. Let d_s denote shortest-path distance, truncated at s (use s also for disconnected pairs). This is a metric on N; its distances on any finite requested set are computable. Let d_∞ be extended shortest-path distance on the graph consisting of only permanently valid witness edges.

The connected components of the permanent graph are exactly the E-classes: a witness gives a direct edge for every related distinct pair, and transitivity prevents an edge-path from escaping its class. In fact
     
    d_s(x,y) ≤ d_∞(x,y),       lim_s d_s(x,y) = d_∞(x,y).

For the inequality, if a permanent shortest path costs less than s, all its edges already appear. Otherwise truncation suffices. For convergence, fix any integer bound B. There are only finitely many edges of total individual weight ≤B. Every false edge among them eventually fails and never re-enters. Once those tests have run and s>B, any path of cost at most B uses only true edges. This gives convergence also when the limit is infinite. No decision about the permanent graph is used in constructing a seed.

## The landmark coordinates and the tower

Use the [intrinsic tagged spine banks](https://github.com/eliottcassidy2000/math/blob/a4c1e09933fcfc812345e4692d2d8c8bba8840cb/research/hardy-tagged-halting-tower-completes-at-omega-spine-classification.md). For stage s≥1 and landmark 0≤z≤s use bank n=(s+1)²+z, set h_x(n)=s+1+d_s(x,z), and use h_x(n)=1 at unused banks. The occupied blocks of indices are disjoint, and 1≤h_x(n)≤n+1. Every profile is unbounded. The triangle inequality and the landmark z=y at all sufficiently large s prove the exact formula

    sup_n |h_x(n)−h_y(n)| = d_∞(x,y),

including infinite distance. Thus the coding preserves the *least common shift* needed for the two increasing product filtrations to contain each other, not just the answer to an isomorphism test. For a finite sanity check, take permanent weighted edges 0–1 of cost 2 and 1–2 of cost 3, with a spurious shortcut of cost 1 until stage 8 and a spurious edge 2–3 until stage 12. At stage cap 32, the sup of observed differences on the first three vertices is exactly 2,3,5 on the corresponding pairs, and it reaches the cap on all pairs to vertex 3.

The tagged-spine theorem now gives first complete rung ω for every seed, the same full projections onto all finite lists of terminal banks, and L_x≅L_y iff d_∞(x,y)<∞ iff x E y. At the level of any uniformly total profile family the upper bound is exactly of the required form ∃B∀n |h_x(n)−h_y(n)|≤B, so this is universality at Σ⁰₂ on effective seed indices. This does not claim an upper bound for arbitrary group presentations or a solution with finite input tables.

The structural move is that a growing sieve acts on *edges with finite budgets*, not on a single distinguished element per race. Taking distance to every landmark converts transitivity into the uniform bound simultaneously across all banks. The same reduction can be inserted into the Frobenius-slot limit theorem; it does not require a second group-theoretic proof in that model.
