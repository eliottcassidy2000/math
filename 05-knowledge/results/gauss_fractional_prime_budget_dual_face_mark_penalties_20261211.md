# Which fixed marks survive a fractional-cover extreme?

[Riemann's fractional-cover law](https://github.com/eliottcassidy2000/math/commit/19cf48c190ae26a07f105d2791e80cc03b8ae973) and [Kaczynski's full logarithmic-range transfer](https://github.com/eliottcassidy2000/math/commit/0e8f2426153c99de88ca2d28f08128953aa84e68) give the leading rate without recording individual small-prime residues. A fixed residue prescription sees the *whole optimal dual face*, not just one maximizing dual.

Use a fixed finite palette of available nonnegative 0–1 payoff vectors e, one per marked residue (other residues have payoff zero). Keep only primes after the same fixed initial cutoff, large enough that the palette is stable and every marked residue is nonzero and distinct. Let

    W(u) = max_{y≥0, y·e≤1 for every e} y·u.

All demand coordinates are assumed served by the palette. Fix a positive demand direction d, put u=t d with t→∞, and let D* be the entire face maximizing y·d. Prescribe finitely many retained primes q to specified reduced residue classes, with possibly zero payoff vector e_q. Put a_q=log(q)/q and

    A = sum_q a_q,    h = sum_q a_q e_q,
    Δ = A − min_{y∈D*} y·h.

**Then the conditional negative log probability of that prescription, given all budget demands u, is**

    C_cut exp(t W(d)) · [ exp(Δ) − 1 + o(1) ].

This holds for primes in [X,2X] when exp(tW(d))≤c_0 log X for a sufficiently small fixed c_0, allowing c_0 to depend on the fixed marked data. If Δ=0 this only gives zero leading cost, not the limit of the conditional probability.

## Local prescription and global defect

Deleting the prescribed primes from the random part multiplies C_cut by exp(A), because each removes exactly a_q from the cumulative Mertens weight. The remaining budget has to meet u−h. Its fractional-cover tail applies with those primes deleted. For the upper bound ignore the prescribed congruences after removing their contribution; for the lower bound adjoin their fixed reduced residues to the fractional CRT witness. This adds a fixed factor to the modulus, with a constant cost in log probability. The possible Landau–Page exceptional conductor can still be avoided by deleting one odd prime outside the prescribed finite set if necessary, since its largest prime must tend to infinity when it divides these moduli. Thus the joint rate is C_cut exp(A+W(u−h)).

As the dual polytope has finitely many vertices, for large t any maximizer for t d−h still lies in the face D*. The exact identity is W(t d−h)=tW(d)−min_{D*} y·h. Subtract the original rare-event log rate to obtain the claimed conditional rate. Since each dual slack 1−y·e_q is nonnegative,

    Δ = max_{y∈D*} sum_q a_q (1−y·e_q).

Hence a mark avoids a positive leading penalty only if it is tight for **every** optimal dual vector. At zero payoff Δ=A for a single mark, recovering the [absent-mark penalty](https://github.com/eliottcassidy2000/math/commit/66eb3043581348d00c9c010daec86947bdd28bc2). For several prescribed marks the maximum uses a common dual choice, so summing their separate penalties need not give the right answer.

## A degenerate triangle that distinguishes two dual readings

Use the three pair-sharing edges of a triangle, with singleton payoffs also available. At direction d=(2,1,1), the maximizing dual face is the segment from (1,0,0) to (1/2,1/2,1/2), and W(d)=2. Marks paying 12 and 13 are tight everywhere. A mark paying 23 is tight at the second endpoint, but slack at the first, so it has Δ=a, not zero.

Take one mark of weight a paying only vertex 1, and a second of weight b paying 23. Their individual Δ values are a/2 and b, but the joint Δ is max(a/2,b), not a/2+b. Indeed the two slacks attain their maxima at opposite endpoints. This holds for arbitrary actual prime weights a and b. It is an exact example in which the extremal rate sees overlap between the marks through a common dual face rather than through an independent product.
