# Fixed/subdiffusive phase precision: Maxwell law for exact endpoint multiplicities

2026-12-24. This follows from the [asymptotic interval fiber theorem](https://github.com/eliottcassidy2000/math/commit/6da94364e24ead30b9d78317bb241a7f693beb2f) and [pinned Plasma T2](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/two_paths_common_bits.tex#L123-L156). It strengthens the [fixed phase Θ(h^−1/2) minimum mass](https://github.com/eliottcassidy2000/each-problem/commit/91699b4065885182e2c0773c0d5aaaaa98eef571) and the [half-log entropy estimate](https://github.com/eliottcassidy2000/each-problem/commit/449186c030c9f82d40e810345972ac7987c24709), without asserting a sharp minimum-mass constant.

Let r be dyadic, T the denominator order of 3 (T=1 for integer r), b_h=T/√h→0, and |r| bounded. Let L_h count the formal endpoint fiber size of a uniformly chosen h-bit word at r. Then

    b_h L_h ⇒ X,   density f_X(x)=(4/√π)x² exp(−x²), x>0.

All fixed positive moments converge. In natural entropy units the exact endpoint entropy satisfies

    H(W(r)) = h log 2 − log(√h/T) − (1−γ/2−log 2) + o(1),

where γ is Euler's constant. This includes the fixed phases and start zero. It does not identify the stationary isotropic-grid entropy or ordinary Collatz.

## 1. Compare the full companion mesh to coarsened meshes
Use the two-sided stationary equivalence relation i~_h j of equality of actual states and adjusted counts from the interval-fiber proof. Set p_h(j)=P(0~_h j). For all i,j, by transitivity,

    |1_(0~i)−1_(0~j)| ≤ 1_(i not~ j).

The pair lemma uniformly bounds E of the right side by C(1+|j−i|T)/√h for bounded phase, since d=(i−j)T and beta=0. For each fixed ε>0 choose q_h=ceil(ε/b_h), so q_h b_h→ε. Retain indices q_h times integers. This is the same companion partition construction with spacing q_h T (even if not the minimal denominator order), and the interval-fiber proof applies word for word to this sublattice. The crucial properties are affine integrality, stationarity, the T2 estimate and the integer-gap stopping hit; none requires minimality of spacing. Consequently its root-class cardinality L_h^(ε) has limiting distribution

    P(L^(ε)=ℓ)=ℓ[F((ℓ−1)ε)−2F(ℓε)+F((ℓ+1)ε)], F(x)=erfc(x).

This is a sublattice count, not necessarily a word minimum for the original phase.

To compare full and coarsened counts inside |i|b_h≤R, partition the integers into consecutive blocks of q_h sites starting at k q_h and replace all membership indicators in a block by the one at its start. The preceding transitivity inequality bounds the expected scaled absolute error by O(R(ε+h^−1/2)) plus endpoint rounding O(ε). The omitted tails of both counts have expected scaled mass O(∫_(R−O(ε))^∞ exp(−x²/2) dx + ε exp(−(R−O(ε))²/2)), by the two-binomial Hoeffding bound p_h(j)≤2 exp(−j² b_h²/2) for j≠0. Thus first taking h→∞, then ε↓0 at fixed large R, then R→∞, full scaled count and ε times the limiting coarsened count have the same weak limit. No independence or exact interval assertion for the full fine mesh is needed.

## 2. The limit of the coarse cardinality law
The law of ε L^(ε) converges by Riemann sums to x F''(x) dx=(4/√π)x² exp(−x²) dx. For x bounded away from zero this is the central second-difference approximation; near zero and large x use positivity and the fact ∫_0^∞ x F''(x) dx=1 by integration by parts. The limiting probability is therefore the claimed Maxwell law.

Uniform integrability of every fixed positive power follows directly on the original mesh: if b_h L_h>4R+3, at least (2R+1)/b_h members must lie outside |j|b_h≤R. The expected scaled tail there is O(∫_(R−b_h)^∞ exp(−x²/2) dx+b_h exp(−(R−b_h)²/2)). Markov gives a Gaussian upper tail up to a polynomial factor, uniformly as b_h→0.

For the logarithm at zero use the first q positive companions. Each fails with probability ≤C(1+jT)/√h. If L_h<q/2, at least q/2 of these q companions fail; Markov yields P(L_h<q/2)≤C'(1+q T)/√h. Choosing q=ceil(2x/b_h)+2 shows P(b_h L_h<x)≤C'' x for b_h≤x≤1 (since T≥1); below b_h the event is impossible. This gives uniform integrability of the negative logarithm near zero. The positive logarithm is already handled by the upper tail. Hence E log(b_h L_h)→E log X. Since X² has gamma density with shape 3/2 and scale 1, E log X=(1/2)ψ(3/2)=1−γ/2−log 2, by the gamma duplication and recurrence formulas. Finally H(W|W(r))=E log L_h for uniform words, giving the stated constant.

## Boundary of the result
Weak convergence and the small-mass bound alone do not give convergence of inverse first moments. The limiting Maxwell inverse mean is 2/√π, so the natural sharp conjecture is (√h/T) M_h(r)→2/√π. Proving it still needs uniform integrability of 1/(b_h L_h) or a sharper rare-small-fiber estimate. The existing Θ result bounds its order but does not establish this limit. The archived [fiber entropy versus support distinction](https://github.com/eliottcassidy2000/math/commit/804bcf76f605f197871a42bb579eb2b9cd473838) is exactly relevant: fixed-count injectivity plus pairwise overlap can identify the typical fiber law, while the minimum count samples rare low-occupancy fibers disproportionately.
