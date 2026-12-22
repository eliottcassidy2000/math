# Erdős #25: sharp fractional divisor-cover distortion for every depth of a fresh-prime tree

Extends [Heraclitus's effective packet cover sunflower theorem](https://github.com/eliottcassidy2000/math/blob/67ff8e9f854f63f396219c3726a62543f2e2ee65/research/heraclitus-erdos25-effective-packet-cover-stopped-width-with-unbounded-row-read.md). **Proved sharp at every finite depth; restricted arithmetic application via that stopping theorem, not unrestricted #25.**

## Model

A finite rooted tree has one distinct prime p_v per vertex, all residues zero. Each leaf represents an actual outside modulus equal to the product of the primes on its root-to-leaf path. Its cylinder is the corresponding divisibility event. The tree packet is the union of those leaf cylinders; let β be its Haar probability. A fractional cover may use ANY containing divisor cylinders of any leaf row (not just prefixes), weighted so every leaf's cover weight is at least one. Its optimum reciprocal-modulus cost is λ. Height h counts edges on the longest root-to-leaf path (single leaf h=0).

**Theorem:** For every h the sharp supremum of λ/β over these trees is R_h, where
    R_0=1,
    R_(h+1)=1/(1−exp(−1/R_h)).
In particular R_1=1/(1−e^(−1)), exactly the sunflower factor, and
    R_h = h/2 + (log h)/6 + O(1).
There is no uniform distortion constant if packet depth is allowed to grow. The exact finite-height factors suffice for the effective-packet stopping theorem whenever packet heights are uniformly bounded, even though individual primes can occur in arbitrarily many leaf rows.

## Exact fractional optimizer

A guard of positive weight can cover only a row containing all its prime factors. Its factors lie on one chain, and if v is its deepest selected factor, every covered row descends v. Replace the guard by the entire root-to-v prefix. It still covers every previous leaf, may cover more, and has no larger cost. A modulus-one guard is dominated by the common root guard. Thus the fractional optimization reduces exactly to the rooted prefix tree.

Conditional on the parent path, let c_v be the normalized optimal cost to cover all leaves below v, and a_v their conditional Haar union. A leaf has c_v=a_v=1/p_v. For an internal node,
    c_v = (1/p_v) min(1, Σ_w c_w),
    a_v = (1/p_v)(1−∏_w(1−a_w)),
where w runs over its children. For the first identity, putting fractional weight t on the node leaves a proportion 1−t of the covering demand in each child. Child subproblems use disjoint leaf sets, so the minimal residual is linear in 1−t; the optimum is at t=0 or1. This proves the fractional/integral equality and exact recurrence. The probability recurrence uses the independent prime-coordinate banks in different subtrees.

## Sharp uniform distortion at height h

Assume c_w≤R a_w for all child subtrees of height≤h. With s=Σ_w a_w, the parent ratio is at most
    min(1,R s)/(1−e^(−s)).
For 0<s≤1/R it is increasing, since s/(1−e^(−s)) is increasing; beyond 1/R it decreases. Thus its maximum is R'=1/(1−e^(−1/R)). Induction yields the displayed bound; R increases, so unequal child heights cause no issue.

To see that the bound is sharp as a supremum with actual distinct primes, strengthen the induction: for any prescribed root prime (outside any finite banned set), construct a tree of height h with c_root=1/p_root and c_root/a_root arbitrarily close to R_h. This holds at h=0. At height h+1 choose many large distinct child root primes from an unused divergent reciprocal-prime reserve so that their reciprocals sum in [1,1+η], each ≤η. For each child independently construct a sharp subtree with the prescribed prime at its root, using fresh disjoint primes everywhere (only finitely many forbidden primes at each subconstruction). Hence Σ c_w approaches 1 from above, max a_w→0, and Σ a_w→1/R_h as η and the child approximation errors tend to zero. The product of (1−a_w) tends to exp(−1/R_h), and c_root=1/p_root. The parent ratio approaches R_(h+1). This uses finite trees throughout; no attainment at a finite tree is claimed.

Finally 1/(1−e^(−x))=1/x+1/2+x/12+O(x³) as x→0. Substitution yields R_(h+1)−R_h=1/2+1/(12R_h)+O(R_h^(−3)). First R_h=h/2+O(log h); then summing 1/R_h=2/h+O(log h/h²) gives the stated logarithmic correction.

## Consequence for effective packet stopping

Use these as finite outside packets sharing arbitrary core cylinders. If each packet has height at most H, then λ≤R_H β uniformly, and the bounded packet-read hypothesis from Heraclitus applies. Neither uniform row read nor uniform number of leaves is needed. For unbounded depth, the sharp law shows why simply iterating the sunflower approximation multiplicatively is unnecessarily costly, but also why no universal constant survives. The appropriate additional condition is control on the depth-weighted packet mass on the finite-W sector, or another direct cap on the actual λ/β. This does not establish such control for arbitrary packets.

## Three historical transfers

- [October guarded 27 residue tree](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/05-knowledge/results/paid_guard_cover_tree_20261005.md) keeps a complete guarded partition rather than a bare count of children. Here choosing a whole prefix versus its paid children is an exact fractional-cover recurrence.
- [September Berggren ternary ray decoder](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/05-knowledge/results/ternary_berggren_20260925.md) separates the inherited address from literal arithmetic ancestry. Here every prefix guard is certified by actual prime divisibility, not only a tree drawing.
- [December CRT tree terminal-hazard threshold](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/05-knowledge/results/heraclitus_erdos25_supercritical_crt_tree_terminal_hazard_threshold_20261211.md) already uses fresh prime independence across child banks and whole surviving-cluster probability. Our finite-depth ratio gives a separate exact price for covering those terminal union events.

