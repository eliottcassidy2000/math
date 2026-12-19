# A mixed cover pays for its lowest growing layer, not its lowest tested layer

Let a fixed powerful-window event be specified by nonnegative linear tests on the logarithms of finitely many disjoint prime-valuation layers (exact exponents between cutoffs, and one top powerful layer). Let its full Haar tail have cover cost α>0, optimal face P, and active coordinate set I, as in the [marked cover law](https://github.com/eliottcassidy2000/math/blob/307d8190d50653ac2e0690e879d6f61e105a9369/research/erdos367-935-general-cover-face-limit-and-leading-constant.md). Write m_i for the minimum prime exponent of coordinate i, let r=min_(i∈I) m_i, and set g=(r−1)/r. Layers with smaller minimum exponents may occur in the tests; the assertion only assumes they are zero throughout P.

At T=X^σ, if 0<σ<g/α, the liminf of the full empirical fraction divided by its full Haar main term is at least

    E_(x uniform on P) ∏_(i∈I) ρ( σ x_i / [m_i(1−ασ/g)] ).

In particular the full coefficient survives as a one-sided lower bound through the endpoint

    σ ≤ g/(α+g M),    M=max_(x∈P,i∈I) x_i/m_i.

This extends [Paley’s fixed-square-bank crossover](https://github.com/eliottcassidy2000/math/blob/84f3ac4ad6767921abc47f901ea6b00ef08365c2/research/erdos367-935-smooth-cube-fixed-square-bank-empirical-crossover.md) and [the Dickman finite-box floor](https://github.com/eliottcassidy2000/math/blob/ad231318ec732ee9ae57009d7a912d5ff858a2bf/research/littlewood-powerful-window-finite-box-optimized-dickman-floor.md). The key is to retain lower-layer effects on the leading constant without paying their slower empirical rate.

## Use a fixed bank for all exponents below r

Take a prime bound B fixed independently of X. Keep exponents below r only for primes p≤B; all such marks are read from one fixed congruence label modulo ∏_(p≤B)p^r. Keep all exponent layers starting at r or above for primes p≤Y=X^θ. The latter layers are deterministic functions of the truncated B_r vector: exact exponent intervals are then separated by inspection. This proxy is pointwise contained in the true event, because no prime-power mark is duplicated and the tests are nonnegative.

For fixed B and θ, the [truncated finite-box theorem with a fixed label](https://github.com/eliottcassidy2000/math/blob/8636b4e617feb659bc69c036740fb369f80d141b/research/gauss-erdos-higher-powerful-and-smooth-window-box-rates.md) gives discrepancy O_(B,ε)(X^(−g(1−θ)+ε)). This is negligible versus T^(−α)(log T)^d provided θ<1−ασ/g.

The leading constant of this Haar proxy follows by the proof of the [Dickman face tilt](https://github.com/eliottcassidy2000/math/blob/17e04582e4ef3ece573b916a997d1e2e8cc93570/research/erdos-powerful-prime-truncation-dickman-face-tilt.md), with the lower integer coordinates read through the fixed bank B. In detail, condition on its finitely many congruence labels; on each label the lower exponents appear only as finite normal shifts. All positive-scale carriers have degree at least r and the same prime cutoff Y. Therefore the only face bias is ∏ρ(x_i/(m_iθ/σ)), independent of those shifts. When B increases after the sample limit, the omitted lower marks increase to their full values under the discrete tilted law. The transverse weights increase to the full weights because all constraints are nonnegative; the full boundary integral supplies a finite dominating weight. Hence the constant ratio tends to the displayed Dickman average with θ/σ in place of η. Now let θ increase to its permitted endpoint and use continuity. Keeping B fixed until after the finite-sample limit is essential.

## Example: cubic total with a square floor at every site

Test ∏_(i≤k) B₃(n+a_i)≥T and each B₂(n+a_i)≥T^(a_i'), with a_i'≥0 and S=∑a_i'≤1. The cover cost is α=2/3. All exact-square layers are forced to zero, because the cube test already requires unit total cubic share and cubic allocations meeting every floor exist. The active cubic face is

    c_i≥a_i',  Σ c_i=1,

so M=(1−S+max a_i')/3 and the full coefficient survives one-sided through σ=3/(4−S+max a_i'). For equal floors and k=3 this rises from 3/4 at zero floors to **9/10** at floors 1/3, where the face is a point and the exact-square integer marks can still change the leading constant. The latter event is genuinely mixed: the cube total alone does not force the three square floors. This is not a claim about the unrestricted cube-only event at σ=9/10 or an upper bound on any individual window.

Archive comparison: [the forced-zero boundary law](https://github.com/eliottcassidy2000/math/blob/a52f7daf021ed08c1a5073bc60e128ebdf7f4e4a/research/gauss-powerful-cover-face-boundary-law-forced-zero-sites.md) explains why a small scale cannot be erased from the constant; [the tableau sharing constraints](https://github.com/eliottcassidy2000/math/blob/bf18224c8e5006e7e44c3a81ffec606b6ad13f04/research/weil-powerful-sliding-windows-total-uplift-tableau-law.md) change which allocations can occur without changing the power exponent; [the cubic-tilt breakpoint law](https://github.com/eliottcassidy2000/math/blob/32adc7a2d3c4718bf201f9b14ac7d2fefde05ad8/research/erdos367-935-square-cube-all-width-crossover-breakpoints.md) gives concrete distinctions between exact low marks and their logarithmic projection.
