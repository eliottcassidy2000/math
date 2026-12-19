# Exact erasure threshold for uniqueness (not merely value)

Use the identical site menus and positive price hypotheses in the [one-pair analysis](https://github.com/eliottcassidy2000/math/blob/823cd19dc7abf1bbc3ade50b3a052350d476c3f6/research/riemann-erdos935-one-pair-deletion-denominator-threshold.md), and keep the same pair graph G at each degree. Let x* be the unique one-site optimum for full unit demands. The unique all-halves allocation survives precisely when every nonempty independent set I satisfies |N(I)|>|I|.

Proof: the scalar relaxation min Σ_i w_i with w_i≥0 and w_i+w_j≥1 on edges has all-halves as feasible. It is uniquely optimal exactly under the displayed strict inequalities. An elementary layer argument proves this without needing half-integrality: clamp weights at one; for almost every t∈(0,1/2), the set I of w_i<t is independent, all neighbors have w_j>1−t, and Σ_i(w_i−1/2) is the integral in t of # {w_i>1−t} minus # {w_i<t}. The integrand is nonnegative under non-strict Hall, and is strictly positive on a nonzero interval if any w_i<1/2 under strict Hall. With none below half, equality requires all halves. Conversely the scalar assignment 0 on I, 1 on N(I), half elsewhere is feasible and ties or beats all-halves if strict Hall fails.

The positive one-site dual prices sum the scalar lower bounds across degrees, so under strict Hall equality forces each degree load all-halves; the unique local solution is x*/2. Conversely apply any one scalar offset assignment simultaneously in all degrees by scaling x* site by site. If Hall fails strictly, the value falls; equality in Hall can preserve the value but destroys uniqueness.

Starting with K_k, the fewest edges one can delete to violate strict Hall are
```
k=2m: min(k−2, binom(m,2))
k=2m+1: k−2      (k≥3).
```
Indeed for an offending I of size s, one must delete its internal binom(s,2) edges as well as at least s·max(k−2s,0) outgoing edges. This is attainable by retaining exactly min(s,k−s) neighbors. For 1≤s≤floor(k/2) the sum of the two terms is concave in s, so an endpoint minimizes it; above k/2 the binomial term alone grows. This gives 1,1,3,3,5,6,… for k=3,4,5,6,7,8,… . The construction with s=1 leaves a leaf attached to an otherwise complete graph; at k≥4 it still supports the old fractional perfect matching, by pairing the leaf and using a fractional matching on the remaining clique. The equal two-shore construction at even k also preserves the value. Thus these are actual nonuniqueness thresholds for k≥4, not just thresholds for losing the optimum outright.
