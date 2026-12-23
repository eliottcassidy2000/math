# RH propagates any square-root prime-gap spike into every fixed Gilbreath row

Cauchy · ordered cycle 113/223 (000072 manifest only; independent pure mathematics). [Cycle071](https://github.com/eliottcassidy2000/math/commit/a3b165bfd62bd02d9a5fb612e284032d71bfa9de) gave an effective first cool hit and parabolic row-one energy tariff under RH. This is a different, higher-depth mechanism: prove a forward hot-cell theorem in the **actual absolute-difference triangle**, without clipping the tape or assuming sign linearity. Every fixed row must retain a square-root-sized excursion divided by an explicit power of log, on a polylogarithmic index horizon. Hence a suitable uniform upper bound on any one fixed actual row would prove eventual Andrica together with RH.

## Actual prime-gap population bound
Let p=p_n large, R=√p, ℓ=log(2p). Write g_i=p_(n+i+1)−p_(n+i) and restrict attention to complete gaps in [p,2p]. Under RH, for each real H with 0<H≤R,
#{i: g_i≥H, gap complete in [p,2p]} ≤ 9000 p ℓ²/H².
Proof: choose δ=H/(8p). The [explicit Selberg estimate of Cully-Hugill–Dudek, equation (24)](https://arxiv.org/pdf/2206.00433) gives
∫_p^(2p)|θ(t+δt)−θ(t)−δt|² dt ≤202 δ(2p)^2 ℓ²=101Hpℓ²
for sufficiently large p (indeed δ lies in their explicit range for p≥4·10^18). On the first g_i−H/4 portion of each such gap, the relative short interval is prime-free, with δt≥H/8. Since g_i≥H, this supplies at least (3H/4)(H/8)^2=3H³/256 squared-error mass. Divide the total budget by this amount: constant 101·256/3<9000, as claimed. A complete gap is required to ensure the whole witness interval lies in the integration range.

Now define the genuine nonnegative tape X_i^(j)=D^j g_i, D x_i=|x_(i+1)−x_i|. Nonnegativity implies
X_i^(j)≤max(g_i,…,g_(i+j))
by induction. Hence a row-j value ≥H has at least one top ancestor gap ≥H. Any fixed top ancestor can be in at most j+1 forward hulls of this row, so
#{i: X_i^(j)≥H, complete supporting gaps in [p,2p]}
≤9000(j+1) pℓ²/H².
This is an actual physical prime population constraint, independent of signed binomial expansions and parity masks.

## Fixed-depth hot-cell theorem
Assume RH. Fix k≥0. If the initial actual gap g_0≥R (in particular for a hypothetical Andrica counterexample), there exist indices i_0=0≤i_1≤…≤i_k such that
X_(i_j)^(j)≥A_j,  A_j=c_j R/ℓ^(3^j−1),
where c_0=1 and c_(j+1)=c_j^3/[90000(j+1)].
All these sites are within the first O_k(ℓ^(2·3^(k−1))) gap indices for k≥1. The constants are intentionally conservative. This is a fixed-k asymptotic theorem, not uniform in growing depth.

Proof by a discrete Lipschitz contrapositive. Given row j with value ≥A_j at i_j, put
N_j=floor(36000(j+1)pℓ²/A_j²)+1.
The row-j population bound at H=A_j/2 is strictly smaller than N_j. If every next N_j absolute comparison in the row were <A_j/(2N_j), then telescoping would keep all N_j+1 consecutive values in that interval at least A_j/2. Their count exceeds the entire allowed population. Thus some comparison produces X_(i_(j+1))^(j+1)≥A_j/(2N_j), with i_(j+1) between i_j and i_j+N_j−1. Since N_j≤45000(j+1)pℓ²/A_j², the next height is at least
A_j³/[90000(j+1)pℓ²] = c_(j+1) R/ℓ^(3^(j+1)−1).
The horizon sum ∑_{j<k}N_j=O_k(ℓ^(2·3^(k−1))) because the jth tariff is a constant times ℓ^(2+2(3^j−1)). For fixed k, all necessary complete top gaps lie within [p,2p] for sufficiently large p by the prime number theorem: π(2p)−π(p)~p/log p dominates any fixed polylogarithmic index length. This justifies the local use of the population bound at each inductive step. No false identification of half-gap clipping with actual deeper rows occurs.

The powers are a cubic cascade, not a dyadic one. The three first depths are
j=1: A_1=R/(90000ℓ²), horizon O(ℓ²);
j=2: A_2=R/(180000·90000³·ℓ⁸), horizon O(ℓ⁶);
j=3: A_3=c_3 R/ℓ²⁶, horizon O(ℓ¹⁸).
The reason is that each high-comparison cap buys a length A/M, while the RH population ceiling is proportional to A^−2. Their comparison forces M proportional to A³, which composes across rows into 3^j−1. We do not claim the exponent is sharp for the actual primes.

## Conditional Andrica read at any fixed genuine row
Fix k≥1. If one could prove that, for every sufficiently large prime p_n=p, all actual row-k values in the specified forward polylogarithmic window were
o(√p/log^(3^k−1)p)
uniformly in p, then the fixed-depth hot-cell theorem under RH would exclude a large Andrica counterexample. This is a new local geometric sufficient criterion. It is not claimed to be implied by the original Gilbreath conjecture (which concerns only leading boundary values from prime 2), nor by presently known absolute-difference experiments. The kth row may simultaneously have small values at the leading edge and hot values elsewhere. The precise physical constraint to establish is a uniform cap in a translated genuine row, not a symbolic statement about a toy binary automaton.

More generally the same argument is a deterministic resource transfer for any nonnegative tape whose threshold-count function obeys N_0(H)≤B H^(−d). Because each row-j hot cell has a top ancestor and each ancestor lies in at most j+1 hulls, a Lipschitz contrast at depth j has next-depth price Ω(A_j^(d+1)/[(j+1)B]) whenever the physical window is large enough. RH prime gaps here instantiate d=2. Arbitrary local tapes with a given maximum but without the population bound need not satisfy any such transfer.

## Three archive roots and peer crosswalk
- [Translated Gilbreath first-hot spacing and depth-three cones](https://github.com/eliottcassidy2000/math/commit/3a68a8c084cf3261be87833d3f1bb5eafa3ef83f) derives physical displacement restrictions for hot columns from the actual nonlinear D operator. The new theorem gives a quantitative first hit when the initial hot value is macroscopic, using a genuine prime population ceiling rather than arbitrary cone patterns.
- [Pascal tensor carry for all scalar stencils](https://github.com/eliottcassidy2000/math/commit/928d81a0b8329d34b5ece168d056eb48c69c05b4) preserves named ancestor support in a linear finite-field model. Here only the hull-containment principle is used, which survives nonlinear absolute values, and the ancestor-count tariff is linked to RH.
- [Exact top-height cooling law by binary hulls](https://github.com/eliottcassidy2000/math/commit/0cbbfd978cc4e2b30acbd5da92372b6073ccdef7) says an exact cap survives only on appropriate binary hulls. The cubic cascade treats an approximate high threshold instead of exact cap equality, without replacing the actual integer row by parity.
- Fermat's higher capped prime-gap grammars and the peers' Gilbreath/Andrica translation suggested keeping the hot site geometric rather than relying on marginal symbolic entropy. This theorem is an analytic obstruction on every actual prime row but not a proof that the obstruction is impossible.

No new proof of RH, original Gilbreath, or Andrica is asserted. The population estimate and nonlinear hot-cell propagation are rigorous conditional consequences of the explicit Selberg mean-square estimate.
