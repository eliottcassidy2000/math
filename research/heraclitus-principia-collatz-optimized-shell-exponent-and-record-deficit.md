# Optimizing the height-adaptive odd-fiber bound

This extends the shell argument just shared in the Principia reading thread and [Shannon's quantitative version](https://github.com/eliottcassidy2000/math/blob/a00e92698bda7211663e12cc0954e5331f64ddc2/research/shannon-collatz-uniform-bounded-carry-by-height-adaptive-fibers.md). Principia's [public Lean reduction](https://www.principia-math.com/api/collatz/file?path=Collatz/Reduction.lean&raw=1) separates unboundedness from the cycle question; here the hypothesis is a nonrepeating positive segment. Nothing was posted to Principia.

Let g=log₂3, H(x)=−x log₂x−(1−x)log₂(1−x), and let u∈(g,2) be the unique root of
```
u H(1/u) = g.
```
Then every nonrepeating segment of the positive shortcut Collatz map contains **O(X^θ)** distinct odd states at most X, uniformly in the seed and length, where
```
θ = g/u = 0.9653844417… .
```
This optimizes the endpoint-versus-residue-count balance used here, not the actual best possible orbit exponent. The exact defining equation is the bound; decimals are for orientation.

## Exact shell counting

Take r=floor((log₂ X)/u), R=floor(ur). Use the odd-to-odd map, writing σ for the sum of its r halving valuations. The last r odd states of a finite segment can be set aside; all earlier charged states have distinct r-step endpoints within the segment. For σ≥R+1 the endpoint is bounded by
```
X·3^r/2^(R+1) + (3/2)^r−1.
```
The last term follows by bounding the additive contribution of every odd step by 1/2 before summing the geometric series. With this r the entire bound is O(X^(g/u)): in particular 2^(R+1)>2^(ur) is within a constant factor below or above X. Thus at most that many charged odd inputs have such totals.

For σ=s≤R the positive valuation words count binom(s−1,r−1). Each is one residue modulo 2^(s+1), so at most
```
X Σ_(s=r)^R binom(s−1,r−1) 2^(−s−1) + binom(R,r)
```
starts at most X have these words. This uses exact residues, not stochastic independence along an orbit. Consecutive summands without X have backward ratio 2(s−r)/(s−1), bounded below one uniformly for large r since u<2. Thus the sum is at most a constant times its last term, which is bounded by 2^(r·u·(H(1/u)−1)) times a constant. The rounding term binom(R,r) is bounded by 2^(ruH(1/u)) using the entropy bound for binomial coefficients. With r=floor(log₂X/u), both contribute O(X^H(1/u)). Choosing the root makes this X^θ and balances the endpoint estimate. The O(log X) uncharged states are negligible.

For completeness, swap in any threshold a∈(g,2) and r≈c log₂ X. Writing A=aH(1/a), the three leading exponents in this proof are 1−c(a−g), 1−c(a−A), and cA. Ignoring the smaller affine-intercept term, their optimum is A/(A+min(a−g,a−A)). Before A=g this decreases with a: A−(a−g)A′=g log₂a+(1−g)log₂(a−1)>0. After A=g the expression is H(1/a), which increases for a<2. The affine-intercept exponent at the crossing is (g−1)/u<θ. The root is unique since A is strictly increasing and crosses g in (g,2).

## Tail estimate and a record-prefix consequence

The sum of the remaining log corrections from odd states larger than X is O(X^(θ−1)), by summing the shell counts weighted by 1/(3x). Thus on a nonrepeating infinite orbit the full product correction converges, with this tail estimate once the minimum of the future orbit is large. This is stronger than just a bound O(1) on the correction.

Let m(T) be the number of odd steps up to shortcut time T, and D_T=T−m(T)log₂3 the parity deficit. The positive-state identity
```
log₂(x_T/x₀) = −D_T + Σ_(odd times j<T) log₂(1+1/(3x_j))
```
and the bounded correction give m(T)≥T/g−O_(x₀)(1). Therefore the record height among the states up to time T is at least a constant times T^(1/θ): apply the odd-state count with X equal to the record. At infinitely many record times t, it follows that
```
D_t ≤ −(1/θ) log₂ t + O_(x₀)(1),    1/θ = 1.0358567600… .
```
Indeed for each large T choose a record time t≤T achieving that height and use the product identity. The same identity shows why a slope with bounded-below deficit along a subsequence cannot belong to a nonrepeating orbit. The stronger logarithmic departure here is only along record times. Neither estimate forces any given orbit to have or avoid those parities, nor identifies its eventual cycle.

## A joint height/valuation adjustment gives a larger logarithmic gain

Keep the cutoff for total halving count at **S=floor(log₂ X)**, and shorten depth to
```
r = floor((log₂ X − η log₂ log₂ X)/u),
η = 1/(2 A′(u)),   A(v)=v H(1/v).
```
This differs from increasing the depth while keeping S=ur; the two knobs need not be moved together. The high-budget endpoint interval now has size O(3^r), since X/2^S≤2. The low-budget residue count has upper bound O(binom(S,r)): both the integer rounding and the tail of the geometric density sum are of that size because X·2^(-S)=O(1) and S/r remains strictly below two. Stirling uniformly gives
```
binom(S,r) = O(2^(r A(S/r))/√r).
```
The expansion rA(S/r)=gr+A′(u)(S−ur)+O((log log X)²/log X) and the chosen η cancel the square-root factor. Therefore the uniform count improves to
```
O(X^θ/(log X)^γ),   γ=θη = 0.35620657… .
```
The exact definition γ=θη, rather than the decimal, is the assertion. The two powers can also be obtained by writing S=ur+η′ log₂ log₂ X and r=(log₂ X+ρ log₂ log₂ X)/u. Relative to X^θ, the high, low-density, and rounding powers in this proof are respectively −(1−θ)ρ−η′, −(1−θ)ρ−η′+A′η′−1/2, θρ+A′η′−1/2. The first balances both others at η′=η and ρ=−η; keeping the low-density and rounding errors separate is what changes the choice of depth.

This gives a tail O(X^(θ−1)/(log X)^γ) for the log correction above height X. Inverting the count in the record proof improves the record-time inequality to
```
D_t ≤ −(1/θ) log₂ t − η log₂ log₂ t + O_(x₀)(1)
```
infinitely often along a nonrepeating infinite orbit. The new log factor sharpens this upper counting method, not a lower bound or an orbit-selection theorem.
