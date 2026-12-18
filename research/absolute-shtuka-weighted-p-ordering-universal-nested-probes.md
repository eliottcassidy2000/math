# A weighted p-ordering gives one optimal continuation bank at every prefix

The [arbitrary singleton-menu theorem](https://github.com/eliottcassidy2000/math/blob/40c7253e52b2ac960ff068051ac86e8dcdc3c8f9/research/absolute-shtuka-arbitrary-singleton-menu-smith-optimal-bank.md) gives an exact score and a residue-tree optimization. There is also an online rule: **any** sequence obtained by selecting a maximum remaining marginal at every step gives a nested optimal bank at all prefix sizes. In particular one can stop immediately at the first nonpositive marginal and reuse that very bank at every larger allowed budget.

Given a finite menu Z with valuations w_z=v(P(z)), choose z not already in B to maximize

    w_z − Σ_(x∈B) v(z−x).

Ties may be resolved arbitrarily. The sequence of chosen gains (through positive gains and truncated at the past degree n) is exactly the descending Smith exponent list, not just its total.

## Proof from the residue tree

For a node C of the residue tree consider the local marginal of a candidate, counting collisions only at C and below. Taking a new candidate through child D gives the child marginal minus |B∩C| if C starts at positive depth. This subtraction is independent of which child is used. At a compressed unary edge of length ℓ the subtraction is −ℓ|B∩C| instead. Therefore if the global rule chooses from D it also chooses a largest available marginal in D. Inductively each child is running the same greedy rule on its own: its marginal sequence is nonincreasing, and the parent takes the largest head of these child sequences before subtracting its common staircase. This is exactly the sorted residue-tree merge that gives the maximum score for each cardinality. The root charges no extra collision. No uniqueness is needed, hence arbitrary ties are sound.

The positive-prefix length is the smallest possible bank that retains all continuation memory, by the exact theorem. The algorithm is the weighted signed form of a p-ordering: maximize depth paid by old data minus overlap with probes already selected. It retains only the next residual chart, not a witness reshuffle on each memory budget.

## Sharp warning: appending a menu element is not appending to the bank

With P=T(T−4) over ℤ₂, start with future sites 8 and 24. Both have weight five; their mutual collision is four, so together they retain six bits. The new site 12 has weight five but collision two with either original site. The optimum after changing the menu uses 12 and one old site, retains eight bits, and is not obtained by keeping the whole old bank and appending. The third probe then contributes zero. Thus the nested result is for one *fixed menu*, not arbitrary streaming growth of the menu.

This is a continuation/certificate result in local interpolation. It does not construct a global shtuka or prove the [moving prime-wall conjecture](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-bounded-suffix-one-late-read-phase-law.md), where the available append menu changes with the actual prime prefix.
