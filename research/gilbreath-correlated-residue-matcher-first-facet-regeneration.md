# The exponentially flat facet turn survives correlated residue colors

The [exact Markov phase-switch law](https://github.com/eliottcassidy2000/math/blob/b66c2b4103edf1f2dd23c9801cfff8dc8b96992c/research/gilbreath-markov-phase-switch-exact-off-grid.md) concerns an ideal two-state switching model. Here use the original **four-score alternating half-gap matcher**, not that model. Take the vertex residue colors from a symmetric two-state Markov chain which repeats its previous color with probability a, 0<a<1. It is the residue colors that are correlated here, not the agreement signs in the ideal switch. No claim is made about actual prime residues having this distribution.

Let S_a(λ) be the optimal long-run reward (selected gaps minus λ times defects, per input site). Then
```
S_a(2)=2(1−a)/(3−2a).
```
For a zero-defect greedy path, after a selected vertex the expected wait to the same color is 2: one step always, plus a further geometric wait of mean 1/(1−a) with probability 1−a. The wait to the opposite color has mean 1/(1−a). Greedy is earliest and hence optimal for the fixed clean sequence. Dividing two clean gaps by the mean combined wait gives the formula. The deterministic two-deletions-per-defect repair proves that price two can do no better.

## A Markov renewal instead of an iid one

Use the same [max-plus reset words and rare defect block](gilbreath-growing-wheel-first-facet-endpoint-regeneration.md) as in the fair model. After 00110 the normalized score is R and the last input color is 0; after 11001 it is its color complement and the last input is 1. These initial conditions are paired by the symmetry of the Markov source. By the strong Markov property and this symmetry, future cycles searched from a fresh empty pattern prefix have identical joint reward/wait law, independently of the preceding cycles.

Let τ_a wait for a reset starting with last color 0 and empty prefix. The exact mean is
```
E τ_a = 1 + 1/a + (1/(1−a) + a + 1/a)/(a(1−a)).
```
One proof groups the proper prefixes of the two reset words into their four lengths, using symmetry. If H_i is the remaining wait from prefix length i (ending in that prefix's last color), then
```
H₁=1+aH₂+(1−a)H₁,
H₂=1+aH₂+(1−a)H₃,
H₃=1+aH₄+(1−a)H₁,
H₄=1+aH₂.
```
The first symbol costs one and enters length 1. Solving yields the displayed mean, reducing to 21 at a=1/2.

Define D_a as the secondary score accumulated in a cycle when optimizing the ordered pair (gaps−2·defects, defects). The first facet endpoint is δ_a=E D_a/E τ_a by the same dominated derivative argument; the explicit recursion for iid prefix counts generalizes by weighting a repeated letter by a and a switch by 1−a. For small ε>0,
```
S_a(2−ε) − S_a(2) − δ_a ε = exp(−Θ_a(1/ε)).
```
For the upper bound, cycles of length below 1/ε−1 cannot switch primary optimizer, and the waiting time has exponential tails uniformly in the past for fixed a: every next block of five has positive probability, at least min(a,1−a)^5, of being a reset. For the lower bound use the exact same long-zero cycle `01 0^(2N) 100110`: it trades four primary points for N+2 defects. For N≈5/ε it has gain at least one and probability at least min(a,1−a)^(2N+8). Thus neither mild persistence nor antipersistence destroys the flat-but-strict turn. In defect-budget coordinates its shortfall from the facet extension remains Θ_a(h/log(1/h)) as h decreases to zero.
