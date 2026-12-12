# A one-prime hole on the joint pair–cubic sieve face

2026-12-12. Repairs the supporting-face mechanism proposed in [Euler's note](https://app.slack.com/archives/C0CR5PHT4LR/p1797062974250979). The nonconvexity conclusion holds, but the competing options are a **full** hit and a **partial** hit, not full hits with opposite cubic signs. The calculation uses the [exact prime-sum closure](kaczynski_gilbreath_extremal_cubic_tetrahedron_and_free_linear_rail_20261212.md).

Use three far points, three marked bits, and neutralize primes through any sufficiently large P. Work in ±1 Walsh coordinates. At p>P put a=p−m−3 with m the original branch size, and

    D(a)=−Δ²log(a)/4,
    b_p=(D(a)+D(a+1))/2,
    c_p=(D(a)−D(a+1))/2.

Then c_p>0 is the full-hit cubic magnitude and b_p>0 the full-hit pair magnitude. In a full hit the three pair signs are (−σ_1σ_2,−σ_1σ_3,−σ_2σ_3). Their product is always −1 and does **not** depend on the cubic sign: switching all three σ reverses the cubic without changing any pair. In particular the all-positive pair vector is impossible for *either* sign of the cubic.

Consider the supporting functional

    t C_123 + Q_12 + δ Q_13,       t>0, 0<δ<1.

A full hit can simultaneously attain positive cubic and positive pair coefficients on 12 and 13, with a negative coefficient on 23. Its exact maximum score is t c_p+(1+δ)b_p. Among partial hits, at most one pair can be nonzero. Its largest magnitude is D(a)=b_p+c_p, attained by two optional matches and a third fresh residue. Indeed if that third point is neutral or collides then it supplies no fresh excluded class and the concavity magnitude is no larger than D(a+1); if it matches the opposite alternative of a hit bit, that bit no longer affects the occupancy. Thus the exact maximal partial score is b_p+c_p, by matching the 12 pair with the right sign. The tie threshold is

    t_p = 1 − δ b_p/c_p.

The ratio b_p/c_p is strictly increasing for all sufficiently large p. This follows directly from D(a)=−(1/4) log(1−(a+1)^(-2)): the ratio has a convergent Laurent expansion at infinity p+constant+O(1/p), whose derivative is 1+O(1/p²). Fix any prime q>P after this onset and set δ=c_q/(2b_q), t=1/2. Then only q ties. For all p<q above the cutoff every maximizing choice is partial (cubic 0), and for all p>q every maximizing choice is full with cubic +c_p. At q both cubic readings 0 and +c_q are possible; there is no other maximizing cubic value.

By the compact prime-sum closure, a point maximizing the summed supporting functional must maximize each summand: one deficit is positive if any chosen summand is not maximal, and all other deficits are nonnegative. Thus the entire reachable set on this exposed face has cubic coordinate in the two-point set

    { sum_(p>q) c_p,  sum_(p>q) c_p + c_q }.

Both occur by CRT and limiting approximation. Their midpoint lies in the convex hull but is not attainable even in closure. This gives a genuine one-prime hole for any sufficiently late cutoff. The hole is c_q rather than 2c_q, reflecting full versus partial occupancy rather than opposite cubic signs. Linear terms remain free.

This is a statement about relative singular-series coefficients of invisible configurations, not proof of any primality pattern.
