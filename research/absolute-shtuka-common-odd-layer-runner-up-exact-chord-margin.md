# The exact runner-up margin of the odd common-layer cycle

**PROVED in the ordinary equal-marginal two-column layer model.** For odd n=2m+1≥5 and strictly ordered x₀<...<x_(n−1), use the [unique antipodal-step optimum](https://github.com/eliottcassidy2000/math/blob/461e781f6a5312e55cbb19815a1aa09768aabd3c/research/heraclitus-source-common-layer-crossing-matching-and-odd-cycle.md). Let C be its cycle. Edges have weight w_ij=log|x_j−x_i| and are chosen with layer probabilities μ_ij summing to one and incident totals 2/n. The optimum μ* puts 1/n on every edge of C.

For every noncycle chord e={u,v}, walk along the unique **odd-length** C-path u→v with edge lengths l₁,...,l_(2k+1). Put
```
Q_e = [l₁ l₃ ... l_(2k+1)] / [ |x_u−x_v| · l₂ l₄ ... l_(2k) ],
Δ = min_(e not in C) log Q_e.
```
Every Q_e>1. The exact loss of any law μ relative to μ* is Σ_(e not in C) μ_e log Q_e. In particular it loses at least Δ times its probability of choosing an off-cycle layer. Among **different extreme laws**, the smallest positive loss is exactly Δ/n. A closest competitor can be constructed by a single chord insertion. Arbitrary mixtures can have arbitrarily small losses, so the phrase runner-up here refers only to extreme laws.

## The alternating odd path is both the dual and the feasible exchange

Solve y_i+y_j=w_ij on the n edges of C. Over the reals this linear system is nonsingular, since alternating around the cycle returns the negative of the start value in the homogeneous system. Summing equations with alternating signs on an odd u→v path gives y_u+y_v as the corresponding alternating sum of edge log lengths. Thus y_u+y_v−w_uv=log Q_e.

Positivity does not require separately estimating that rational product. Add mass s to chord e, and adjust successive odd-path edge masses by −s,+s,−s,...,−s. Each intermediate vertex has net zero change and the chord compensates the two endpoints. For any s up to 1/n this yields a feasible law. Since the original optimum is unique, the gain for s>0 must be strictly negative, proving Q_e>1. The optimal score equals Σ_i (2/n)y_i. For any feasible μ the same sum is Σ_e μ_e(y_u+y_v), giving the exact loss formula.

An extreme law has edge weights in {1/n,2/n} when positive, by the usual odd-cycle / isolated-edge form on scaling to unit degree. Any distinct extreme law has some off-cycle edge (C alone determines its masses), so its loss is at least Δ/n. Insert a minimizing chord with s=1/n in the preceding exchange. On the odd path the edge masses alternate between zero and 2/n; the unaltered even path plus chord gives one odd cycle, with masses 1/n. The other surviving edges are isolated matching edges, hence the competitor is extreme, and its loss is exactly Δ/n. No search over all extreme laws is needed: precompute alternating path products, then compare the rational Q_e for O(n²) chords. This finds the exact margin, with arbitrary sign canceled only by the fixed projective layer objective, not by independent prime choices.

For x=(0,1,2,3,4), C may be read as 0,2,4,1,3; the unique least Q is Q_(0,4)=9/8, giving runner-up loss (1/5)log(9/8). The old board has two pairs of length 2 on the short cycle side; the new chord uses the odd path 0,3,1,4 of lengths 3,2,3. At n=3 the degree constraints already determine the only feasible law, so there is no runner-up. This is a marked matching margin in the ordinary lattice sector, not a proof of the arithmetic height axiom.
