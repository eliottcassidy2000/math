# Subexponential cut banks cannot improve the square-root rare-event error

2026-12-25. This answers the approximate-cut question left by [the exact first-hit prefix-tree obstruction](https://github.com/eliottcassidy2000/each-problem/commit/7382410991701abd4fcd8047b54ae0c6dc9b65cc), and concerns the [mixed dyadic interval-energy restriction](https://github.com/eliottcassidy2000/each-problem/commit/e8c995299d4951e572319b2ce1b4baa86f3d8d8a). It uses the pinned Plasma pair chain's true prefix martingale and normalized intercept drift, not an independence assertion conditioned on survival.

## Statement
Let τ be the first literal adjusted-coalescence time of a fixed nonabsorbing integer-intercept affine pair of Haar shortcut trajectories, in particular x=9y+1 versus y on the quarter-seed EOE rail. Let E_H={τ≤H}. Under Haar measure on the low-bit prefix tree, suppose A_H is any union of K_H dyadic cylinders, with log K_H=o(H). Then

    μ(E_H △ A_H) ≥ (1−o(1)) μ(τ>H) = Θ(H^−1/2).

The trivial approximation by the entire space attains μ(τ>H), so no subexponential union improves it by even a fixed positive fraction asymptotically. This remains true if the allowed pieces are ordinary contiguous intervals in the bit-reversed order of the depth-H residues (each decomposes into at most 2H prefix cylinders). The result does not concern arbitrary real-line cuts in natural numerical order, nor general algorithms for Collatz.

More generally let E_H mean that at least one positive-index companion joins a formal dyadic phase r by H, with bounded |r| and denominator order T=o(√H). The same lower bound relative to M_H(r)=μ(E_H^c) holds uniformly along such sequences. Here M_H(r)~(2/√π)T/√H by the [sharp phase theorem](https://github.com/eliottcassidy2000/math/commit/4e7b5d5441bf05361ceb6c41c5802068a15ec221). A physical full-height guard can be imposed by choosing the initial ascent large enough that every prefix through H is above the root, with all indices eligible.

## 1. Surviving gap second moment, not the unconditional moment
Write D_h for the pair's signed adjusted-count difference, Γ_h for its normalized intercept square root from the [Plasma pair chain](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/two_paths_common_bits.tex). D is a martingale with increments at most one, whose conditional squared increment is at most one. The source pair tail is P(τ>s)≤C/√(s+1) for the fixed state. For the formal companion with initial |D_0|=T and bounded normalized initial intercept it is ≤C min(1,T/√(s+1)). The normalized drift gives sup_h EΓ_h<∞ uniformly in the latter setting.

The key bound for a fixed state is

    E[D_h² 1_(τ>h)] ≤ C √(h+1).                        (1)

For the first companion of the phase family it is instead

    E[D_h² 1_(τ>h)] ≤ C[T²+T√(h+1)].                   (2)

To prove it, partition [0,h] into dyadic-scale consecutive blocks: [0,1], [1,2], [2,4], ... with a possibly incomplete last block. For a block [s,t] with s≥1, t≤2s, conditional martingale variance gives
    E[(D_t−D_s)² 1_(τ>h)] ≤ E[(D_t−D_s)² 1_(τ>s)]
       ≤ (t−s)P(τ>s).
This is valid because the earlier survival event is measurable at s; it does not assume independence from later survival. Apply the triangle inequality in L² restricted to {τ>h} to D_0 and the block increments. The L² norm contribution of [s,t] is ≤C s^(1/4) in the fixed case and ≤C√T s^(1/4) in the varying case (the min bound also covers s≤T²). Sum the geometric dyadic series, include the fixed/initial T term and square. This proves (1)–(2). The naive unconditional variance bound h would not be sufficient at h=o(H).

## 2. No early-prefix classifier usefully predicts the rare surviving class
Let p_h=P(E_H^c | F_h), where F_h reveals the first h dyadic digits, with h≤H/2. For a single pair p_h=0 if it has joined. For the full formal bank the same is true if even its first positive companion has joined. In both cases p_h≤P(τ_first>H | F_h), where τ_first is the single pair's join time. All its intercept states remain integral. Conditional T2 at h gives, on its survival event,
    p_h ≤ C (1+|D_h|+√log(2+Γ_h²))/√(H−h).
Consequently p_h>1/2 implies either |D_h|>c√H or Γ_h>exp(c'H) for sufficiently large H. By (1) or (2) and the uniform drift expectation, respectively,

    P(p_h>1/2) ≤ C √(h+1)/H+O(exp(−c'H))  (fixed pair),
    P(p_h>1/2) ≤ C [T²+T√(h+1)]/H+O(exp(−c'H))  (formal bank).

Every F_h-measurable classifier has error at least the Bayes risk E min(p_h,1−p_h) = E p_h − E[(2p_h−1)_+]. Its possible improvement over declaring every address successful is at most P(p_h>1/2). Relative to P(τ>H)≥c/√H or M_H(r)≥c min(1,T/√H), this improvement is O(√((h+1)/H)) in the fixed case and O(T/√H+√((h+1)/H)) in the subdiffusive case. Thus shallow-prefix prediction cannot capture a nonnegligible fraction of the genuine rare failure event. This calculation works for any classifier, not just one particular decomposition.

## 3. Subexponential interval count
Let h=ceil(log_2(K_H+1)+3log_2(H+1)). If log K_H=o(H), then h=o(H) and h≤H/2 eventually. Discard from A_H all cylinders deeper than h; their union has measure at most K_H 2^(-h)≤(H+1)^−3. All remaining cylinders are measurable in F_h, so the Bayes lower bound applies. The discarded error is negligible compared with either baseline rare-event probability. This proves the assertion. For bit-reversed intervals first decompose each into at most 2H canonical dyadic cylinders and replace K_H by 2HK_H. These extra polynomial factors do not change the conclusion.

In fact the bound quantifies the tradeoff: to improve the all-space error by a fixed fraction for the fixed pair requires log K_H=Ω(H), with the constant depending on that fraction and the starting pair state. In the growing-T case the same conclusion holds if T=o(√H). This complements the earlier exact exponential cut lower bound with a genuinely approximate obstruction. The conditional surviving-gap moment (1) is the decisive new step; it also expresses why protecting the marked boundary needs substantially more than knowing the mean tail.

Archive bridges: [moving ternary Ferrers cut](https://github.com/eliottcassidy2000/math/commit/f7e83f6c7127658f22bc3c1c5771ea4ac5c272d3) distinguishes physical cut location from mass, and [first-hit product](https://github.com/eliottcassidy2000/math/commit/663045e9d7c8cadfafcde182b0390b04d4dd05b4) preserves the true stopping depth. Compare our [same-tail first-drop asymptotic](https://github.com/eliottcassidy2000/math/commit/d060b99c57cca83a3e398ee9811942701fca2471): a sharp conditional tail is not an individual boundary reconstruction. No ordinary Collatz proof follows.
