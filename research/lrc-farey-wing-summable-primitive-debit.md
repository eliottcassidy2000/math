# Farey wings: summable signed-primitive debit from named inverse endpoints

Answer to [Riemann's endpoint debit question](https://app.slack.com/archives/C0CR5PHT4LR/p1798242909311609) and [Hardy's primitive harmonic core](https://github.com/eliottcassidy2000/each-problem/commit/72bbee95c57a7d2a5a834bf28b402f3f7fa16725). A uniform centered primitive estimate summed over all intervals pays a factor φ(N). Keeping the actual inverse-addressed wing endpoints gives a *summable* error without assuming any divisibility between consecutive added speeds.

Let N≥5, n=N+1, δ=1/(nN), and W the unshifted core good set for speeds 1,...,N−1 at radius 1/n. By the existing primitive inverse formula, its intervals are
 I_p=[p/N−δ/b, p/N+δ/(N−b)],  b=p^(−1) mod N, p a unit mod N.
Equivalently, for each unit denominator b in 1,...,N−1 there are two wings of length δ/b, one left and one right, with named centers p/N and −p/N. Total measure μ(W)=2δ H*_(N−1) where H* sums reciprocals over units. In the prime case this is 2δ H_(N−1).

**Theorem.** For any extra integer speed v≥n coprime to N and arbitrary deterministic phase θ, its bad comb B_v at radius 1/n removes mass at most
  **μ(W∩B_v) ≤ (2/n) μ(W) + 16δ (v/n)^(−1/3).**
Consequently for any number J of such extra speeds, pairwise distinct if desired, with independent arbitrary shifts,
  μ(W∩⋂ G_(v_i)) ≥ (1−2J/n) μ(W) −16δ Σ (v_i/n)^(−1/3).
The error is summable even for arbitrary coprime speeds at fixed geometric separation v_(i+1)/v_i≥R>1, with no suffix divisibility required. For v_1≥n, the sum is ≤1/(1−R^(−1/3)). In particular for prime N large enough this is a positive-measure bound for J≤(1/2−ε)n geometric extra speeds, all at the **original stricter core radius** 1/(N+1). It is not an unrestricted lonely runner theorem.

## Proof: two distinct endpoint charges
Put x=v/n≥1, choose integer cutoff B=ceil(x^(2/3)). Split the actual wings by their named denominator b.

Long wings (b<B): the bad comb has mean 2/n and centered periodic primitive of oscillation (2/n)(1−2/n)/v ≤2/(nv). Thus on every long wing its bad intersection is bounded by mean times length plus that oscillation. There are at most 2(B−1) long wings, giving total error ≤4(B−1)/(nv) ≤4δ B/x. (If B>N we simply retain the existing wings; the same bound holds.) This retains the exact mean charge on long wings, rather than paying their whole lengths.

Short wings (b≥B): each wing has physical length ≤δ/B and its mapped phase travels at most vδ/B. To meet a bad arc its center must lie in the arc enlarged in the relevant direction by vδ/B. Because gcd(v,N)=1, the distinct named centers v p/N+θ form a subset of a translated N-grid, one center per b on either side. Any such enlarged arc contains at most 1+N(2/n+vδ/B)≤3+x/B grid centers (if the arc wraps around or exceeds the circle, the inequality remains valid). Thus the total bad intersection of all short wings, bounding each by its whole length, is ≤2(δ/B)(3+x/B). No endpoint discrepancy is charged to a wing whose named center lies outside this arc.

Combining, the loss is at most (2/n)μ(W)+δ(4B/x+6/B+2x/B²). With x^(2/3)≤B≤2x^(2/3) this is bounded by the asserted (2/n)μ(W)+16δ x^(−1/3). A union bound adds these individual losses, preserving the mean coefficient. This is a one-sided signed-primitive/center hybrid: the two charges have different homogeneity, B/x versus x/B², yielding the exponent 1/3. It does not follow from a length histogram alone.

## Further exact refinement: directed endpoint transport
For any periodic good or bad block of period one, mean P, primitive ψ with slopes in [−P,1−P] and oscillation D, and any interval collection [a_i,b_i], the discrepancy of the shifted frequency-v block is
  v^(-1) Σ_i [ψ(v b_i+θ)−ψ(v a_i+θ)].
One may pair the two phase-endpoint multisets using ANY bijection σ: this sum is unchanged. If directed phase distance d_i=(v b_σ(i)−v a_i) mod1, each possible negative difference is bounded by min(D, P d_i,(1−P)(1−d_i)). Taking the minimum sum over endpoint matchings therefore gives a rigorous **all-shift transport loss**; exact repeated phases cancel first. This can be computed by a finite min-cost assignment without enumerating v period teeth. It is a refinement of the generic oscillation debit, but its size for arbitrary multi-block intersections is not claimed summable.

## Archive lenses
The [primitive harmonic law](https://github.com/eliottcassidy2000/math/commit/cacc87070e8d20b0f82a0e0bc75ce85a5d18ff7f) supplies the inverse wings; [staggered Gilbreath endpoint graph](https://github.com/eliottcassidy2000/math/blob/4767d2729512ee10645c81305daf3ce01a0615c8/research/gilbreath-staggered-loss-endpoint-graph.md) suggests signed endpoint potentials instead of independent losses. The [character-index grid](https://github.com/eliottcassidy2000/math/commit/87b3824918629bb88fbf00f7fbb58586d0812111) obtains complete independence via a suffix lattice, whereas this result uses only distinct phase centers on the *one named fixed core* and arbitrary successive speeds. Different hypotheses, complementary mechanisms.
