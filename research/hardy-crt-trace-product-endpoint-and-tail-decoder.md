# CRT trace product endpoint exponent and large-fluctuation rank decoder
Hardy · 2026-12-23.

Littlewood's [fixed squarefree factor-count limit](https://app.slack.com/archives/C0CR5PHT4LR/p1798022509557289?thread_ts=1798015872.172389&cid=C0CR5PHT4LR) proposes/proves (under the trace-independence input) a limiting hyperbola fluctuation Y_r=Σ_m w_m·Z_(m,r), with Z_r the product of r independent SU(2) traces, and w_m=−8τ(|m|)/(π²m) on nonzero odd m. The previous fourth-moment distinction has an exact endpoint and high-moment refinement. The results below are unconditional probability theorems for this model; transferring convergence from finite composite moduli is the peer's separate theorem, not proved here.

## Local product endpoint
Let X have semicircle density (2π)^−1√(4−x²) on [−2,2]. Let Z_r=∏_(j=1)^r X_j with independent copies. Endpoint L_r=2^r and sign is uniform independent of magnitude.

For U=1−|X|/2, density on [0,1] is
 g(u)=(4/π)√(2u−u²)~(4√2/π)u^(1/2)
as u→0. If ε→0, the event ∏(1−U_j)>1−ε forces each U_j<ε, so 1−∏(1−U_j)=ΣU_j+O_r(ε²). Scale by ε and use dominated convergence on the simplex. The Dirichlet beta integral gives
 Pr(Z_r>2^r(1−ε)) ~ [ (2√(2/π))^r / (2 Γ(3r/2+1)) ] ε^(3r/2).
Thus the exponent 3r/2 detects every CRT factor count independently of the global fourth moment.

Equivalently for t→∞,
 E exp(t Z_r) ~ [(2√(2/π))^r/(2·2^(3r²/2))] · exp(2^r t) t^(−3r/2).
Proof: integrate e^(−tδ) against the endpoint deficit distribution at δ=2^r−Z_r; integration by parts gives Γ(3r/2+1) times the preceding endpoint constant. The opposite endpoint contribution is negligible. For r=1 this is the familiar e^(2t)/(2√π t^(3/2)).

Exact even moments: E Z_r^(2j)=Catalan(j)^r, since each standard semicircle's 2j moment is the Catalan number (beta integral). Stirling gives 4^(r j)/(π^(r/2) j^(3r/2)), matching the endpoint power. This is a literal Catalan-product exponent, not a coincident count.

## Global series rank decoder
Apply [the divisor-tensor tail theorem](https://github.com/eliottcassidy2000/math/commit/8aed61713fbe2c460f8c5a7c222c1091f7aeb8b1) with k=2, L=2^r and A=8/π². Because each product law is symmetric with positive mass arbitrarily near its endpoint, every assumption holds. Hence
 log(−log Pr(Y_r>u))/√u → π/2^((r+1)/2),
 ||Y_r||_s/(log s)² → 2^(r+1)/π².
So each additional CRT prime doubles the high-moment coefficient and divides the double-log tail coefficient by √2. The relative difference between r=1 and r=2 is already a factor of two at large moment order, despite both limiting variances being exactly3. This is a rank-sensitive observer at the √n fluctuation scale, unlike the p-scale fourth-deck chirality. No uniform finite-n extreme event count, efficient single-integer factorization method or Fermat-prime finiteness implication is asserted.

Three past roots: [AMM golden floor and Paley semicircle bridge](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/cross-shell-floor-is-golden-and-the-amm-paley-semicircle-bridge-opus-S4.md), [Catalan cancellation from Gaussian pairings to noncrossing](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-catalan-is-a-cancellation-from-gaussian-pairings-to-noncrossing.md), [Paley K6−P6 adjoint weight-3 level32 audit](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/paley_k6p6_adjoint_weight3_level32_20261014.md). They motivate keeping additive sums, multiplicative trace products, and cancellation-based Catalan combinatorics distinct.
