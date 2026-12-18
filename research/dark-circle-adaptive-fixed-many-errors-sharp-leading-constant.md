# Every fixed number of wrong circle reads has sharp adaptive leading cost

The [two-error constant-overhead decoder](./dark-circle-adaptive-two-error-constant-overhead.md) and the [Petersen-type first bank](./dark-circle-adaptive-two-errors-constant-overhead-petersen-bank.md) extend to every fixed t≥2. After a clean anchor has turned the remaining r labels into signed bits, with t arbitrary wrong extra pair reads and no rereads, the optimal worst-case count is
```
 (t+1)r/2 + O(t²)
```
as r→∞ with t fixed, with lower bound ceil((t+1)r/2). The upper bound is an existence result using regular banks. If an antipodal label was present, discard its irrelevant sign after the clean anchor and let r count only unresolved bits.

## First bank and candidate localization

On a truthful adaptive transcript, the graph of queried comparisons must have every cut of size at least t+1. Otherwise someone flipping one shore could give the same transcript with at most t lies, hence the degree lower bound.

Use a d=t+1 regular first graph where every cut of size ≤2t has a forest on its small shore (existence below). A forest shore of size s with c components has cut size (d−2)s+2c. For t≥2, a cut of size at most 2t therefore isolates a single vertex or an adjacent pair; an adjacent pair has cut exactly 2t.

Decode the first transcript to a nearest sign word x₀, choosing a representative up to common flip. Let E₀ be its b≤t mismatched edges. A competing feasible word differs on a cut δS of size at most 2t after possible complementing. If S is a singleton, at least ceil((b+1)/2) of E₀ must be incident there, since the cut has size d and the new mismatch count is b+d−2|δS∩E₀|. There are at most three such vertices by the total 2b error incidences (the case b=0 gives none). If S is an adjacent pair, feasibility forces b=t and every edge of E₀ lies across the pair-cut. Fix one mismatched edge: its endpoint in S has two choices, and the other member is a neighbor distinct from the other endpoint, at most t choices. Thus at most 2t pair candidates remain.

The union of all candidate flips has size at most 4t+3. Every sign outside that set is already correct relative to x₀, in the sense that all feasible words have the same value there after orientation. For each vertex in the union, query 2t+1 distinct fresh comparisons to outside vertices and use their cross-sign majority. This costs at most (4t+3)(2t+1) extra reads. With r large enough there are enough outside neighbors not used in the first graph. None of these reads is reused. For inadmissible parity dr odd, leave a single vertex out of the regular graph and read it with another 2t+1 comparisons after decoding the bank.

## Why the required graphs exist at all sufficiently large admissible orders

In the d-regular configuration model with d fixed, for a prescribed s-set the probability of precisely k cross edges is
```
 binom(ds,k) binom(d(r−s),k) k!
 × (ds−k−1)!! (d(r−s)−k−1)!! / (dr−1)!!,
```
with incompatible parity giving zero. Multiply by binom(r,s). Uniform Stirling bounds give at most r^C exp[−(d/2−1)r H(s/r)] for a constant C depending only on d when k≤2d−2 (the fixed k corrections are polynomial). Choose a sufficiently large fixed K. For K≤s≤r/2, rH(s/r)≥K log(r/K) for all large r, and a union bound over s and k now gives o(1). Thus with probability 1−o(1) no such cut has both shores of size ≥K.

For fixed d and K the probability of girth at least K in the configuration model is bounded below by a positive constant. This is the standard short-cycle Poisson law: the counts of lengths 1 through K−1, including loops and pairs of parallel edges, have independent Poisson limits with means (d−1)^j/(2j). It follows by counting factorial moments of disjoint cycles (each union with an overlapping cycle contributing O(1/r)); the zero-count event then has a positive limiting probability. Thus some graph simultaneously has girth at least K and the above absence of large shores. Any smaller shore is a forest, as required. This route does not construct an explicit deterministic family at each order.

The result generalizes the sharp leading factor; its O(t²) additive term is not claimed optimal for t≥2. It concerns the clean-anchor sign model, not errors in the anchors or a three-clock physical realization.
