# Exact infinite dual for the fractional divisor envelope

Follow-up to [the fractional envelope and anchor theorem](erdos25_fractional_divisor_envelope_20261210.md). The finite-scale budget has an attained, scale-independent form. In particular the optimizing costs in the example are exact, even though the activated rules themselves need not fill their Haar envelopes pointwise.

Let T be any countable family of rules (q,b), after deduplication by (q,b mod q). Write τ(X) for the finite program of the preceding note. Its limit L exists because τ is increasing and ≤1 (use the divisor 1). One has

    L = min Σ_{d,r} w(d,r)/d
      = sup Σ_(q,b) y(q,b),

where the first extremum is over all nonnegative infinite envelopes satisfying every rule constraint, and the second is over nonnegative *finitely supported* weights on rules satisfying all cylinder capacity constraints. The first extremum is always attained; the second need not be.

Indeed, extend finite optimizers by zero. Their total cost is ≤1 and hence for each fixed cylinder 0≤w(d,r)≤d. Diagonal extraction gives coordinatewise convergence. Each rule's constraint contains at most the finitely many divisors of q, so passes to the limit. Fatou gives cost ≤L. Restriction to any finite cutoff proves the opposite inequality. The finite LP dual, extended by zero, gives the dual statement because every constraint involving a nonzero rule uses a divisor of that rule.

There is also a direct lower certificate: every feasible envelope pointwise majorizes the profinite union of the unactivated rules, without any truncation. Integration gives L≥Haar(union). For any subcollection of the distinct valuation groups from the previous note the valuation envelopes are disjoint and saturated. Their cylinder weights attain exactly their Haar mass, so L=Σ_j 4^(−j) over the selected j. For the tail j>J this is 4^(−J)/3, for arbitrarily large negative anchors. The original linear budget diverges on every such tail.

This identifies exactly which quantity is stationary under enlarging the integer height: not the best collection of cylinders, which may keep changing, but its optimal cost, which converges to a genuinely global divisor cover.
