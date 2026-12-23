# Full stable high-Walsh endpoint has superexponential two-term growth

The forest/pseudoforest/fixed-surplus sectors gave exponential growth ρ^−δ times polynomial factors. For the full stable high endpoint of the A000568 weighted flip spectrum, the situation changes completely as the defect grows. Let H_δ be the number of all sign-compatible complementary support types of defect δ=2e−v, with matching components removed and an optional isolate retained. By the component parity rule, this is the corresponding stable high-degree multiplicity (δ=2s for even tournaments, δ=2s−1 for odd, top-minus-s). Then
\[
\boxed{\log H_\delta=\tfrac12\delta\log\delta-\delta\log\log\delta+O(\delta).}
\]
In particular on either parity rail the stable top-minus-s multiplicity has logarithm s log s−2s log log s+O(s), rather than fixed exponential growth. Moreover a uniform support in H_δ has nonisolated nonmatching vertex count
\[
v=\delta/(\log\delta)^{1+o_{\mathbb P}(1)}.
\]
This identifies the layer where unrestricted cyclic surplus overtakes the fixed-surplus kernel asymptotics.

## Upper bound

Discard the optional isolate, adding at most one to δ; write Δ=δ or δ+1. The remaining graph has v vertices in components of size at least three. If c is the number of components then c≤v/3 and e=(Δ+v)/2. Connectivity of components implies Δ≥v−2c≥v/3, so v≤3Δ.

Every such unlabeled graph can be described by an ordered plane spanning forest (root each component, impose some child and component order, use preorder labels), then a set of remaining labeled edges. The number of plane forest shapes is ≤4^v by adjoining a dummy root. The number of extra edges is m=e−v+c≤Δ/2−v/6. Therefore the number of descriptions for fixed v is at most 4^v times the sum of binomial(N,m) over allowable m≤Δ/2−v/6, N=binom(v,2). This upper bound intentionally counts incompatible supports as well.

For v≤2√Δ, the unrestricted edge count gives log descriptions O(Δ). Otherwise v²/Δ>1; the elementary binomial bound gives, uniformly over allowable m,
\[
\log\binom Nm\le m\log(v^2/\Delta)+O(\Delta)
\le(\Delta/2-v/6)\log(v^2/\Delta)+O(\Delta).
\]
Here the residual m log(eΔ/(2m)) is O(Δ). Put t=v/Δ≤3. The last expression is bounded by
\[
\tfrac12\Delta\log\Delta+\Delta\left(\log t-\tfrac t6\log\Delta\right)+O(\Delta),
\]
since −t log t is bounded above. The maximum in t>0 occurs at 6/logΔ, giving ½ΔlogΔ−ΔloglogΔ+O(Δ). Summing over O(Δ) possible v and m does not change this scale.

## Lower bound by rigid connected supports

Choose v≡δ mod2 with v=δ/(20 logδ)+O(1), e=(δ+v)/2. Almost every labeled graph with these v,e is connected and asymmetric. For completeness, use independent random edges with probability p=e/N~20log v/v. A permutation of support t≥2 moves at least t(2v−t−2)/2 unordered pairs. To preserve the edge set, each moved edge orbit of length l≥2 must be entirely present or absent, with probability at most (p²+(1−p)²)^{l/2}≤exp(−p(1−p)l). Summing over at most v^t permutations gives failure probability o(v^−2). Likewise a disconnected graph has a cut of size a≤v/2 with no crossing edges, and the union bound Σ binom(v,a)exp(−pa(v−a)) is o(v^−2). Conditioning on exactly e edges costs only O(√e) by the binomial local estimate, so both conclusions hold with probability 1−o(1) in G(v,e).

A connected asymmetric graph is automatically sign-compatible, and these graphs have no matching-only component or isolate. Each has exactly v! labelings. Hence
\[
H_\delta\ge(1-o(1))\binom Ne/v!.
\]
Stirling with the displayed v,e gives log lower bound ½δlogδ−δloglogδ+O(δ), as required.

## Typical support order

In the upper-bound expression, restricting t≤(log Δ)^(−1−η) for any fixed η>0 loses ηΔ loglogΔ relative to the lower bound. Restricting t≥(log Δ)^(−1+η) loses order Δ(log Δ)^η, dominating both ΔloglogΔ and the O(Δ) errors. The very small v range was already O(Δ). Thus each such outlying set contributes vanishing probability, proving the stated order law. It does not yet determine an exact limiting prefactor for v logδ/δ.

Archive roots: [asymmetric tournament H attainability](https://github.com/eliottcassidy2000/math/commit/ffedbba7148d6388409860cbedaabfc0dc571a9e), [one spanning tree resolves honeycomb alias](https://github.com/eliottcassidy2000/math/commit/9604cb95f08c1a4bd5ae1610201e571f171cc3ca), [order-13 spanning-tree spectral audit](https://github.com/eliottcassidy2000/math/commit/561b0319b6e4eb4fbaf9add9613fad811c725ae3). This is an asymptotic in the stable high spectral deficit, not an ordinary A000568 count as n tends to infinity at a prescribed finite deficit, nor a result about prime gaps.
