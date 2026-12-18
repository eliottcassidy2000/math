# The reversed phase law in a two-prime convergent shell

The [shrinking-shell count](https://github.com/eliottcassidy2000/math/blob/f7d5fc8270dac0fdcb06f36ed384748ea5c9f734/research/gilbreath-shrinking-primorial-shell-power-saving.md) and the concurrent [marked clustering](https://github.com/eliottcassidy2000/math/blob/5b5d6e5d4651c67975685eee7daefe6f5dc1db0d/research/gilbreath-two-prime-mesoscopic-shell-marked-clustering.md) and [microscopic threshold](https://github.com/eliottcassidy2000/math/blob/dc48d3ca746231cd60072a51b7e9ae2d50ceeb73/research/hardy-gilbreath-two-prime-microscopic-shell-diophantine-threshold.md) distinguish accurate totals from accurate named shares. At **convergent radii**, there is a fuller law: reading the shell in increasing log-depth reveals the reversed convergent rotation. A bounded rational drift produces a finite set of moving bands, and even an exactly uniform share marginal can retain complete depth/share correlation within those bands.

## What a convergent shell sees

Fix a>b>0 (for prime support use a=log p₁, b=log p₂), an irrational α=a/b and one fixed drift multiplier C>0. Use phases C exp(ae₁+be₂), e₁,e₂≥1. For a top log-height T set W=T−log C−a−b. If P_j/Q_j is a convergent of α, take a height with (Q_j−1)a≤W<Q_j a. A shell of log width ℓ<b admits at most one second exponent for each n=e₁−1 from 0,…,Q_j−1; it admits that exponent exactly when

    0 ≤ {(W−a n)/b} < h,          h=ℓ/b.

The scaled depth is that fractional part divided by h. The first log share is n/Q_j+O(1/Q_j), and the second is 1 minus the first up to O(1/Q_j). Thus far both inequalities and the positive exponent boundary are exact.

Write M=hQ_j and suppose M→∞ and h→0. Replacing α by P_j/Q_j moves each point on the circle by less than 1/Q_j. At most O(1) grid points change membership, and the scaled depths of the others change by O(1/M); the total count is always M+O(1). On the grid, sites appear in increasing depth as one consecutive *decreasing* string of residue indices. The inverse of P_j modulo Q_j is (−1)^(j−1)Q_(j−1). Therefore the joint empirical law differs by o(1) against bounded Lipschitz tests from

    (r/M, x_j+rβ_j mod 1),       r=0,…,floor(M)−1,
    β_j=−P_j^(-1)/Q_j mod 1 = (−1)^j Q_(j−1)/Q_j mod 1.

Here x_j is the first grid share in depth order. Rounding the number of grid points to floor(M), or having the arc wrap through residue zero, does not change the o(1). The second coordinate is first treated as a circle; it also gives the ordinary [0,1] share limits whenever the limiting measure assigns no mass to the seam.

## Complete subsequential description

After passing to a subsequence take x_j→x on the circle and β_j→β. If β is irrational, or β=c/d is reduced rational and M·|β_j−β|→∞ using local lifts, the limiting joint law is product Lebesgue. Indeed, on any fixed positive-length subinterval of r/M, every nonconstant fixed Fourier mode in the share has mean bounded by a constant times 1/(M||mβ_j||), which tends to zero. Intervals in depth and Fourier approximation give the joint law.

If β=c/d and M(β_j−β)→λ∈R, instead the exact limit is

    U uniform on [0,1],     S = x + J/d + λ U mod 1,
    J independent uniform on {0,…,d−1}.

Split r by its residue mod d and apply ordinary Riemann sums to each class. This covers all non-product limits after subsequencing the signed drift in the extended real line. In the finite-drift case the conditional share law given U is always atomic, so the joint law is never product Lebesgue. Nevertheless the marginal share is uniform if dλ is a nonzero integer: for each surviving Fourier mode m∈dZ, the integral of exp(2πimλ U) vanishes. Conversely for λ=0 its atoms remain; for nonzero λ with dλ not integral the first surviving mode has nonzero mean. This resolves a finer distinction than accurate count versus biased share: **both marginals can be uniform while the marked joint law fails**.

The convergent-grid criterion for joint uniformity is exactly M||mβ_j||→∞ for every fixed m≥1. If it fails then a fixed mode has bounded scaled distance along a subsequence, giving a rational finite-drift limit as above. Bounded continued-fraction digits ensure it for every M→∞: the reversed ratios have only irrational accumulation points, by the expansion [0;a_j,a_(j−1),…,a₁]. If the digits are unbounded, take a subsequence Q_(j−1)/Q_j→0 and choose M on the inverse step scale. For example M=Q_j/Q_(j−1) gives |λ|=1 with d=1 (after fixing sign), so both marginals are uniform but S=x±U mod 1. Taking M much smaller, yet increasing, gives λ=0 and concentration. The required shell width tends to zero since Q_(j−1)→∞. Varying W in the allowed height interval sweeps all circle starts when a>b, so the initial grid shares can approach any prescribed phase. No bounded- or unbounded-digit assertion for a particular log-prime ratio is used.

## Exact finite log(3)/log(2) check

At P/Q=24727/15601, the modular inverse of P is 665. Take

    W/b = 24725 + 17163/31202,    ℓ/b=8/15601.

The eight admitted n, in increasing grid depth order, are precisely 12000,11335,10670,10005,9340,8675,8010,7345. The count is right at an eight-mesh width while the named share stays on a short arc. To check without relying on floating-point floors, truncate the logarithm series log N=2 Σ ((N−1)/(N+1))^(2i+1)/(2i+1) at 90 terms. At scale 10^38, summand floors plus a tail allowance of one unit give

    158496250072115618145373894394781650677 / 10^38 < α
    α < 158496250072115618145373894394781651017 / 10^38.

With these interval endpoints all 15,601 columns have unambiguous floors and shell membership. This is an exact finite two-prime example, not a claim about the infinitely many convergents of this log ratio.

Historical interfaces: [the seven-sector Sturmian partial-sum reframe](https://github.com/eliottcassidy2000/math/blob/401154815921b93818c2e886b81b1b333502f3ee/01-canon/theorems/THM-536-lrc-seven-sector-sturmian-partial-sum-reframe.md) keeps the orientation/initial phase of a mechanical word; [the Collatz finite exit ledger](https://github.com/eliottcassidy2000/math/blob/572182fe2ac12eb611305b61dd380e9575fba742/05-knowledge/results/collatz_refinement_floor_shadows_20261005.md) distinguishes a pooled statistic from its named exit; [the fixed-exponent CRT register](https://github.com/eliottcassidy2000/math/blob/6b6c3d7d3a24653af438c4b82dded9d9fd69008c/research/gilbreath-shrinking-shell-marked-exponent-residue-law.md) shows why named joint images are stronger than separate marginals. The present carrier is an exponent wheel, not actual consecutive primes, leading-wall failures, or an absolute-shtuka descent statement.

## A unimodular carry keeps the finite exponent register

The depth-ordered rotation also determines both original exponent residues jointly. This adds a third mark to [Littlewood's concurrent rational-resonance law](https://github.com/eliottcassidy2000/math/blob/c27043078d70937da4d43eb9990d4b9df01cec54/research/littlewood-gilbreath-two-prime-shell-rational-resonance.md). Use abbreviations P,Q; choose a signed integer step U solving PU≡−1 mod Q and put K=(PU+1)/Q. Starting at the first retained grid column n₀, write F_r=floor((n₀+Ur)/Q). With m₀ the corresponding second *shifted-down* exponent, the exponents minus one are, except for O(1) candidate columns at the shell ends,

    (n_r,m_r) = (n₀,m₀) + r(U,−K) + F_r(−Q,P).

In fact n_r is the canonical representative in [0,Q−1]. In the grid calculation the quantity W/b−P n_r/Q is W/b−P n₀/Q+r/Q−K r+P F_r. Its fractional part stays in the same short arc up to the last slot. The irrational calculation changes the floor only within 1/Q of an integer, hence at O(1) grid addresses. The two columns of the coefficient matrix have determinant PU−QK=−1, so at *every* fixed modulus L the exponent pair is equivalent to the digit pair (r,F_r) modulo L, without losing a carry.

For example, under the same conditional unbounded-partial-quotients hypothesis, take a subsequence with U/Q→0 with fixed sign and choose M~LQ/|U| for any fixed integer L≥2. Then the share and scaled depth each have uniform limit, and the **full pair of original exponents modulo L is uniform too**. Indeed r mod L is independent of normalized depth u=r/M; the carry tends away from finitely many depth boundaries to floor(x±L u) mod L, uniform on all residues for uniform u. The unimodular transform preserves uniformity of the pair. Yet the limiting share satisfies S=x±L u mod 1, so these three uniform marginals still do not give a product law. At the narrower drift |λ|=1 the same computation limits the register to at most 2L pairs, strictly fewer than L² for L≥3, despite both real marginals remaining uniform. All limits are for wheel phases, conditional only as stated; the identities for the carry and its matrix are exact.
