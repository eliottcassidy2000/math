# The growing-wheel support has a quadratic small-price law

Let F(λ) be the long-run optimal score per eligible site, selected gaps minus λ times alternating half-gap defects. For the fair-color model, and hence for the growing wheels via the [marked wheel transfer](https://github.com/eliottcassidy2000/math/blob/0ed833de6816806b28b734d43a899587756506a2/research/littlewood-gilbreath-wheel-defect-support-exact-rational-prices.md),

    F(λ) = 1 − λ/2 + λ²/4 + O(λ³)     as λ↓0.

In particular retaining every site is not optimal at any sufficiently small positive price, despite its correct first derivative at zero. The quadratic gain is an offline switching gain and is not a statement about consecutive prime gaps.

## Compare with an ideal switching score

Read independent fair colors c₀,…,c_n. Let η_i be the defect bit of the ordinary adjacent gap (i−1,i) against its marked alternating target, and let X_i=1−2η_i. The X_i are iid fair signs: every ordered adjacent XOR tape has two equally likely color preimages. Deleting a vertex toggles the phase of the target for subsequent retained *ordinary* gaps. Thus any selection with D deleted vertices induces a sign sequence σ_i recording the phase, with D switches up to an endpoint convention. Conversely any phase sequence is realized by deleting one vertex at each switch. A gap touching a deleted vertex is not an ordinary retained gap. There are at most 2D such old gaps and at most D replacement bridges. Therefore the true defect count differs from Σ_i(1−σ_i X_i)/2 by at most 2D+O(1), uniformly in the input and selection. This uses an absolute bound on the discrepancy between a nonnegative deleted sum and a nonnegative inserted sum, not a penalty for all three incidences.

Define J_λ(c) as the limiting optimal per-step switching gain
     
    Σ_i (λ/2) σ_i X_i − c · (# switches),

with either initial sign free. The uniform deletion comparison gives

    1−λ/2 + J_λ(1+2λ) ≤ F(λ) ≤ 1−λ/2 + J_λ(1−2λ).

For example a fixed phase gives zero limiting switching gain. A change near an endpoint only affects the finite-horizon score by O(1+λ) and vanishes in the limit.

## Exact switching gain on the price grid

When c=Lλ for a positive integer L, run the two best scores A,B for the two ending signs. Write D=A−B. The next difference is clip(D,−c,c)+λX, while the next average score increases by (|D|−c)_+/2. The final maximum differs from the average by O(c+λ), so their asymptotic rates agree.

The normalized chain D/λ has states −L−1,…,L+1. Give weight 1 to each of the 2L−1 interior states |d|<L, and weight 1/2 to each of the four states |d|=L or L+1. The transition rule is a fair ±1 step except that states outside [−L,L] are clipped first. Checking incoming weight at each endpoint and then at interior sites proves stationarity after division by 2L+1. The chain is irreducible, and only the two outermost states increase the average score, each by λ/2. Thus

    J_λ(Lλ) = λ/[2(2L+1)] = λ²/(4c+2λ).

For either c=1±2λ, bracket c between adjacent multiples of λ and use monotonicity of J in the switch cost. Both bounds are λ²/4+O(λ³). Substitute in the previous comparison. This also defines the switching rate at non-grid prices: finite-block optima have a concatenation loss bounded by c, giving their limiting expected rate. The wheel transfer applies to all fixed real prices by density of rational prices and the Lipschitz bound |F(λ)−F(μ)|≤|λ−μ|. The two-dimensional clipped state is a different projection from the four-state exact scheduler; it determines the quadratic term but is not asserted exact at finite λ.
