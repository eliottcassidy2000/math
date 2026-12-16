# Near-balanced Collatz returns have lower entropy on the mod-45 debt clock

Use the [joint 5/9 halving-debt automaton](https://github.com/eliottcassidy2000/math/blob/3f200e50f010eee8149ee54a5ea21effef22a240/research/collatz-joint-five-nine-mark-halving-debt.md). One odd-to-odd hop of valuation j pays debt j−1 minus the charge 1 for a 5 mark or 2 for a 9 mark. The exact zero-debt language has dyadic exponent 0.528095982…, but close returns on one nonrepeating orbit also require a near-balanced shortcut odd count. This lowers the exponent to **0.511421581…** for a bounded-debt return bank, before any further carry test.

Let k be the fixed shortcut lag, D a fixed bound on debt, and o the number of odd shortcut inputs. The number of admissible valuation words satisfying |o−k log₃ 2|≤C for fixed C is
```
O_(C,D)(k^(D−1/2) * 2^(theta k)),  theta=0.511421581594...
```
Consequently in any input interval of length at most 2^k this bounds the actual starts on one nonrepeating orbit with odd endpoints, lag k, debt ≤D, and endpoint/start ratio between 1/2 and 2. The absolute interval location is arbitrary. This does not count all points of such an orbit, cannot multiply independent digit and dyadic address savings, and does not assert that escaping orbits have low debt.

## Two clocks in the hub excursion

Weight a zero-debt edge of valuation j by t^j u. The previous hub decomposition at normalized residue 9 yields the first-return series
```
R(t,u) = u^5 t^15 + (u^3 t^4 + u^4 t^9)/((1−u²t²)(1−u t²)).
```
The two duration-two delays differ: the 15→24→15 circuit costs two odd inputs, while the loop through the residue 5 for the other branch adds one. Thus t^6 u^4 and t^6 u^5 each occur once. Exact replay verified the bivariate series on 259 nonzero coefficient positions through duration 36 against the entire 45-state clock.

Define t(u) by R(t,u)=1 at its first positive value. Use u=u* in (0.72,0.73) with expected excursion odd count divided by expected duration equal to a=log₃2; equivalently u R_u/(t R_t)=a. Direct substitution using the equation brackets this ratio below and above a at the two endpoints. Numerically u*≈0.7241282313, t*≈0.8599898955. The exponent is −log₂t*−a log₂u*. At u=1 the unconstrained odd fraction is ≈0.702007, strictly above a. That explains why the extra balance cuts *return* words but would not give the same improvement to the high-odd class in a one-sided occupancy argument.

## The square-root factor without a local limit theorem

An excursion of duration d and odd count h has weight t*^d u*^h. These are probabilities, since R(t*,u*)=1. The two special duration-six excursions therefore give a Bernoulli choice of odd count 4 or 5 at the same duration. A hub walk of length k with fewer than c k of those special excursions has exponentially small total weight for a sufficiently small fixed c>0: slightly penalize every special excursion and slightly inflate the time weights; the modified first-return sum is less than one by continuity. Summing the resulting geometric series and undoing the penalty bounds the exceptional family by O(exp(−c' k)). Prefixes and suffixes avoiding the hub have exponentially decaying total weight; the avoiding loops have weight u*t* or u*^i t*² with i=1 or 2, all below one. This also bounds walks never reaching the hub.

Otherwise condition on every excursion except the internal choice of the special pairs, and condition on the special slot positions. Duration is unchanged by those choices. The sum of the special odd counts has a binomial point mass O(k^−1/2), uniformly over the target. Total weight of all walks at any fixed duration is O(1): iid excursions have at most one renewal at a given time, and prefixes and suffixes have summable weights. Thus the weighted count at any fixed (k,o) is O(k^−1/2). Removing t*^k u*^o for |o−ak|=O(1) gives the estimate.

With debt ≤D delete the positive-debt hops. There are at most D, each has j≤D+3, and their lengths and insertion sites cost O_D(k^D). For fixed resulting lengths at least one zero-debt run has length Ω_D(k). Use its point-mass bound uniformly over the odd total required after the remaining runs, and sum the latter using their total weighted bounds. The deleted weights affect constants only. Finally the [uniform summable signed carry for a nonrepeating range](https://github.com/eliottcassidy2000/math/blob/8c26d80f2412daf1e3027027a91a7c2bf3589ae0/research/collatz-symmetric-log-barrier-removes-iterated-log-loss.md) gives |o−ak|≤C on a factor-two return: the log height ratio and the carried correction are both bounded. Each odd-to-odd valuation word is one dyadic seed class, so any width-2^k input interval gives at most a bounded number of starts for it.

The finite address calculation is analogous to separating the spatial seam and the address clock in the [older Rule 30 reset card](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/01-canon/theorems/THM-4204-rule30-debruijn-reset-and-dyadic-prefix-saturation.md). The transferable object here is the two-clock excursion state, not a claimed equivalence between dynamics.
