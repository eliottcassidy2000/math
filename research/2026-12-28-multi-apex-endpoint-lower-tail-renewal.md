# Exact logarithmic lower-tail exponent for mixed multi-apex Hamilton heights

Let r≥1 be fixed, b=r+1. Put r arbitrary fixed apex vertices over n transitive old sites. Independently at each old site choose a uniform r-bit outgoing contact word (bit j tells whether apex j beats that old site). The preceding endpoint law gives normalized H/b^n→r! Q Q', where the factors are independent copies of a conditional first-hit probability. We give the exact small-height exponent, a discrete renewal refinement, and finite word tail bounds. This is a statement about uniform mixed contact words, not an absolute selector for all odd Hamilton counts.

## Exact endpoint random variable

Let independent uniform r-bit columns B_t be indexed by t≥1. Independently assign each t to one of b runs uniformly. Label r constrained runs by the apices and one run unconstrained. For a fixed column sequence let Q be the conditional probability that the first occurrence of each constrained run j sees bit B_(t,j)=1. All runs occur eventually with probability one.

A finite-contact Hamilton path has one apex permutation and an assignment of every old site to one of b increasing runs. For any fixed order, if every run occurs in each of the two halves, its legitimacy is exactly the first-contact test in the left half and last-contact test in the right. Relabeling runs by their attached apex makes both endpoint tests independent of the chosen apex order, with opposite bits at the suffix. The probability (under run assignments) that a run fails to occur in one half is at most 2b(r/b)^floor(n/2), independently of the actual contact word. Coupling finite-half endpoint tests to infinite uniform extensions gives the same exponentially small error. Summing over r! apex orders proves the endpoint limit (the rare empty runs are the only places apex-apex arcs matter).

## Strong lower-tail theorem and its exact exponent

Put θ=r log 2/log b. For 0<ε<1/2,
    P(Q≤ε) ≍_r ε^θ.
In particular E Q^(−s) is finite exactly for s<θ (s≥0). For r=3, θ=3/2. For Q,Q' independent,
    P(Q Q'≤ε) ≍_r ε^θ (1+log(1/ε)).
Thus the normalized Hamilton count has lower-tail order ε^(3/2) log(1/ε) in the three-apex uniform contact model, not the one-apex ε log(1/ε) law.

Proof of upper bound by a literal greedy first-hit assignment subfamily. At any stage with k pending constrained labels, wait until the first column on which at least one pending bit is one. For each failed column permit ANY of the b−k already-safe/unconstrained runs; at the successful column choose one named good pending run deterministically and delete its label. Then continue. Given the column sequence these assignments constitute a valid first-hit event; all later assignments are unrestricted once pending is empty. Across the random columns the numbers G_k of failed columns at stage k are independent geometric failure counts with tails P(G_k≥j)=2^(−kj), by fresh independent future columns after each stopping time and the fact that the pending set has exactly k sites. Hence deterministically on the construction,
    Q≥b^(−r) ∏_(k=1)^r [(b−k)/b]^{G_k}.
The exponent controlling each geometric factor is θ_k=k log2/log(b/(b−k)) (here log2 means log(2)). The function k/[-log(1−k/b)] strictly decreases for 0<k<b, e.g. its denominator divided by k is increasing by the integral representation. Thus the unique minimum is θ_r=θ. For k<r, the inverse θ-moments of the factors are finite. Condition on all those other stages, then the geometric tail of G_r gives P(Q≤ε)≤C_r ε^θ. Conversely when initial L columns are all zero, no constrained run may occur in those L positions, hence Q≤b^(−L); their probability is 2^(−rL), giving the lower bound with the appropriate ceiling. Negative moments follow by tail integration. The independent product tail bounds follow by integrating the two-sided power law, or from the exact renewal expression below.

## Discrete renewal and log-periodic leading coefficient

Let G count the consecutive all-zero columns before the first nonzero one; p=2^(−r)=b^(−θ). At each of those G columns the unconstrained run is forced, so exactly
    Q=b^(−G) W,
where W is independent of G, and W has the conditional Q-law given a nonzero first column. The greedy construction from that first nonzero column leaves only r−1 stages, hence E W^(−θ−η)<∞ for some η>0 (r=1: W≥1/2). This makes the following exact asymptotic precise even if the coefficient oscillates with the logarithmic phase.

For any fixed t>0 and integer n→∞,
    b^(nθ) P(Q≤t b^(−n)) → E[p^{ceil(log_b(W/t))}].
Indeed condition on W and apply the geometric tail at the integer threshold max(0,n+ceil(log_b(W/t))). The integrand after scaling is bounded by p^{ceil(log_b(W/t))} and converges pointwise; the stronger inverse moment gives domination. The coefficient is finite and positive, and rescaling t by b gives precisely the expected multiplicative period. It need not be asserted to be nonconstant.

For independent copies, G+G' has exact tail p^j(1+j(1−p)) at integer j≥0. Hence
    (b^(nθ)/n) P(QQ'≤t b^(−n))
       → (1−p) E[p^{ceil(log_b(WW'/t))}].
Dominated convergence follows from the same inverse-moment bound (with an additional log moment). This proves the independent-product logarithmic factor, including its potentially lattice-dependent coefficient.

## Finite word bounds: actual Hamilton counts

For finite n and uniform contacts, set Z_n=H/b^n. There is a constant C_r such that
    P(Z_n≤ε) ≤ C_r ε^θ(1+log(1/ε)) + C_r n^(r−1)2^(−floor(n/2)),
for 0<ε<1/2 (enlarge C_r for bounded small n). Apply the same two greedy processes to the respective halves, one forward for first contacts and one backward for last contacts. Fail only if a process does not finish within its half; that probability is at most the tail of r geometric(1/2) waiting times plus r, bounded by C_r n^(r−1)2^(−floor(n/2)). If both finish, the endpoint assignment subfamilies are disjoint and fix all necessary first/last contacts, leaving all middle assignments free; for any one apex order they yield the product of the two greedy lower bounds. Thus the same product-tail argument applies. This avoids extrapolating a distributional limit to a shrinking threshold without a finite error term.

A matching lower bound holds whenever k=ceil(log_b(r!/ε))≤n−2. Consider all k+1 events whose initial exact all-zero run has length L and terminal exact all-one run length k−L. The two separator columns are distinct, so these events are disjoint and each has probability (1−p)^2 p^k. Every initial all-zero old site must be in the initial unconstrained run before the first apex, and every terminal all-one site must be in the final run, in EVERY Hamilton path. Hence H≤r! b^(n−k)≤ε b^n on these events. It follows that
    P(Z_n≤ε) ≥ (k+1)(1−p)^2 p^k ≫_r ε^θ(1+log(1/ε)).
The uniform limits and bounds describe a physical Hamilton count for a random mixed word; they are not a count of distinct H values.

With common strong end guards (first all-one and last all-zero) the ungarded lower-bound events are disallowed. One can still obtain a one-sided sharper upper tail by using each forced good endpoint to delete one pending label immediately and repeat the greedy estimate with k≤r−1. For r≥2 the resulting single-end exponent is at least θ_(r−1)=(r−1)log2/log(b/2)>θ; in a fixed guarded model this proves an upper bound of that order, not a matching tail theorem. For r=1 the guarded endpoint is bounded away from zero. Exact guarded lower-tail exponents require separate joint control.

## Connections

The result is a renewal clock with a genuine longest initial failed run, not a replacement of endpoint bits by their mean. It connects [two-apex adjacent blockers](https://github.com/eliottcassidy2000/math/commit/d27e87111ccdc336f67880e2d2bfe7da8cb4e0ed), [conditional bit-stopped pressure](https://github.com/eliottcassidy2000/math/commit/5cfd659f002e16406d3806e5a7c7b8018d0d8eac), and the [two-power transfer law](https://github.com/eliottcassidy2000/math/commit/e2d10398e69300d1509c65f49fd9c49957bafb0e). For r apices the endpoint birth event and the absolute arithmetic image remain distinct, just as the finite-prefix language is distinct from an infinite positive address. Chan–Pak remains open.
