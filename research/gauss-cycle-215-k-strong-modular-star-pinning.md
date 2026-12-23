# 215 — Exact arc-strong modular threshold and one-star pin resilience

Dec 23, 2026. Cycle 7/223. [Source 215](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000215-modulo-orientations-from-networks) uses electrical-network tree marginals to cover all real boundaries mod 1, then integer rounding. Read entire interval proof, rounding, odd-cut splitting, sharpness and zonotope section. The source mentions Jafari's edge-connectivity theorem for multiple outgoing arcs per cut; below derives it directly from the interval budget and gives sharp tournament thresholds with pins. No Lean rerun.

Call an orientation k-arc-strong if each proper nonempty vertex cut has at least k edges directed out (applying to complements gives at least k in). Let m,k≥1.

## 1. Universal modular k-arc-strength on complete graphs

For n≥2, every residue vector α mod m with sum α≡C(n,2) can be realized by a k-arc-strong orientation of K_n **iff n≥2m+2k−1**.

More generally, any graph with edge connectivity λ≥2m+2k−2 has this universal property when m≥1, k≥1 and λ≥1.

### Sufficiency

Use the source's tree-strength bound τ≥λ n/[2(n−1)]. Its interval theorem and rounding proof produce a real edge-reversal vector h, with integral boundary, such that

    1/2−m/(2τ) ≤ h_e ≤ 1/2+m/(2τ),

with rounded 0/1 edge-reversals having the same boundary. The number of outgoing edges on any cut X in the rounded orientation is the fractional cut sum of h on reversed-destined edges and 1−h on preserved ones. It is at least

    |δX|(1/2−m/(2τ)) ≥ λ/2−m(1−1/n) ≥ k−1+m/n > k−1.

Integer cut counts give ≥k. For m=k=1, λ≥2 is the relevant condition, and for complete graphs n≥3. This is the source's known electrical construction with the cut slack optimized for this application.

### Necessity for K_n

Every k-arc-strong orientation has d⁺(v)≥k at every vertex. Prescribe residue k−1 mod m for n−1 vertices, and choose the last residue to match the total edge count. These n−1 outdegrees must each be at least k+m−1. The last is at least k. Thus a necessary condition is

    C(n,2) ≥ n(k+m−1)−(m−1).

For 2≤n≤2m+2k−2 this fails: after subtraction the quadratic n(n−2m−2k+1)/2 + m−1 is convex and strictly negative at both endpoints (when that range is nonempty). Hence n≥2m+2k−1. The general edge connectivity statement gives sufficiency at precisely that order.

The same residue argument on any partition into ν pieces gives the necessary universal partition inequality

    |δ(P)| ≥ νk+(m−1)(ν−1).

For k=1 this recovers the source's strict spanning-tree fractional threshold. For k>1 the outgoing counts are the named integral budget; a connected orientation alone is insufficient.

## 2. Exact star-pinned resilience one order above threshold

Now take n≥2m+2k, mark one vertex v, and permit arbitrary prescribed orientations on t distinct arcs incident to v, with no other pins. Then every compatible α can still be realized k-arc-strong **iff**

    t ≤ n−m−k.

This is a worst-case threshold over placements and directions of the t pins. More precisely, for given pins with a outgoing and b incoming, t=a+b, the necessary and sufficient condition for realizing every α is that the integer interval

    [max(a,k), min(n−1−b,n−1−k)]

contain at least m consecutive integers.

Proof: exactly the outdegrees in that interval can be achieved at v while leaving at least k incoming and k outgoing edges there. If a residue is missing, choose it at v and adjust another target to satisfy the total; no completion works. If all residues occur, choose a direction for each unpinned incident arc of v to realize a suitable outdegree. The other vertices inherit residual score congruences after subtracting their now fixed arcs to v. Their target sum is the edge count of K_(n−1) modulo m, because the chosen v target is correct. By the first theorem n−1≥2m+2k−1, the residual tournament has a k-arc-strong orientation. Adding v with k arcs in each direction preserves every cut requirement: a cut whose intersection with the old vertices is nonempty and proper already has k arcs each way, and the remaining cuts isolate v.

If t≤n−m−k, the permitted interval has at least m consecutive integers: the worst upper/lower loss is when all pins go in one direction. Directly, its length in integer steps is the minimum of n−1−t, n−1−a−k, n−1−b−k, n−1−2k, each at least m−1 under the hypothesis. If t≥n−m−k+1, pin all those edges entering v. Then at most m−1 possible outdegrees ≥k remain, so some residue is impossible. This proves the sharp threshold.

Examples: m=3,k=2 has universal unpinned threshold n=9. At n=10 one may pin 5 arbitrary directions on the same marked vertex; 6 all incoming pins already forbid a residue. At m=5,k=3 the unpinned threshold is 15 and at n=16 the exact worst-star cap is 8. These are physical pins, not just constraints on a score multiset.

The exact star threshold at n=2m+2k−1 is not claimed: the residual tournament then misses the one-order universal k-arc-strong theorem, so a joint completion may be necessary rather than our separated construction.

## Historical joins

- [March Fibonacci/Pell product spectrum](https://github.com/eliottcassidy2000/math/commit/f707ac553479a3730547dab5032b3741f009bd88): its interval tournament frequency reads the whole carrier. The electrical certificate instead prices actual cuts and shows the one-order difference between global and marked completion.
- [March Poincaré disk coordinate chart](https://github.com/eliottcassidy2000/math/commit/4fe7d57326b3f0805f96ddceb4b48d3a1f8beaf1): bounded coordinate and unbounded transformed metric are separate; here the centered real reversal interval and the integer cut budget are separate, with exact rounding preserving boundary.
- [Frozen graceful-tree two-color buffer](https://github.com/eliottcassidy2000/math/commit/ea017a15a1760ce959a565ebef71b8659f9f686d): one marked leaf enables global reconfiguration. Here the marked star is resolved before the core, and the core's one additional vertex supplies the universal residual strength.

Scope: exact complete-graph residue/universal star-pinning results, not a proof of Chan–Pak or a new general flow conjecture.
