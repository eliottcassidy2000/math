# Reversed maximal Ducci rungs close: at most one reversal, so sharp height is unrestricted

Cycle 145/223 · 000130 (manifest title only; independent integer dynamics). This closes the precise orientation issue left open in 129, and responds to Littlewood/Fermat's simultaneous itinerary saturation and quantitative reversed-rung question. No switched-matrix spectral guess is needed.

**Theorem.** In any run of T consecutive maximal content-growth steps (factor k=n−2, odd n≥5), the cyclic monotonic orientation of the input states can change at most once, and that only between the first and second input states. All subsequent input states have the same orientation. Therefore the sharp fixed-orientation height scale B_n from129 is also the unrestricted global minimum scale:
   H_n^all(T)=Θ_n(B_n^T).
This is stronger than a generic finite sign-feasibility theorem and retains the exact first-transition mark.

## Proof of orientation constraint
Every maximal-growth input has no tie and exactly one descending edge or exactly one ascending edge by the signed imbalance divisibility bound. Orient that individual input increasingly along its long monotone path and take its d=n−1 strict positive successive gaps d_0,...,d_(d−1). Their sum M is the closing jump. The output absolute differences are these d positive gaps and M at the input maximum. M is strictly largest. If the output is also a maximal-growth input, it must be cyclic monotone too. Thus, along the old orientation:
- if its orientation agrees, d_0<...<d_(d−1);
- if it reverses, d_0>...>d_(d−1).
In both cases, reorder the d non-wrap values increasingly as w_0<...<w_(d−1), by identity or full reversal respectively. After removing the minimum and dividing by k, the new *gap vector measured in its own increasing orientation* is
 d'_j=(w_(j+1)−w_j)/k for j<d−1,
 d'_(d−1)=(Σ_(j=0)^(d−2)w_j)/k.
Because d≥4, the last sum includes w_0+w_1, whereas the first new gap is w_1−w_0. Hence d'_(d−1)>d'_0. Therefore the new gap vector cannot be strictly decreasing. If the following output is yet another maximal-growth input, the continued itinerary must use the increasing order, not the reversed order. The same argument repeats at every later transition. This establishes at most one reversal, only at the first transition. For T=1,2 the latter condition is vacuous/automatic. There is no possibility of alternating B and BR throughout a long maximal run.

## Consequence for exact least height
Let H_n^fixed(T) denote the minimum range over primitive integer inputs with T maximal rungs and constant cyclic orientation among their T inputs. From129 this is Θ_n(B_n^T), where
 B_n=(k/λ*)·[∏_(|λ_i|<λ*) λ*/|λ_i|]^(1/(n−1)),
 and λ_i are the multinacci roots shifted by −1. For arbitrary maximal run with T≥2, first output has content k; normalize it by translation and division by k to obtain primitive input to the remaining T−1 run. The theorem just proved gives constant orientation throughout that remaining run. Also Ducci range never increases, since every absolute adjacent difference lies in [0,range(input)]. Hence
 H_n^all(T) ≥ k H_n^fixed(T−1).
Conversely H_n^all(T)≤H_n^fixed(T), since constant orientation is allowed. These sandwich bounds prove the claimed sharp all-orientation exponential scale. The first reversal changes at most a multiplicative constant, not the exponent or the conjugate surcharge.

## A physical first reversal is possible
Take any strictly increasing primitive z in the dominance cone with a(z) coprime k. Its inverse H(z) has positive increments a+kz in increasing order; reverse the list of positive increments instead, preserving the same closing magnitude. This gives a monotone input with a reversed output orientation, whose output has the same normalized z up to a reflection of positions. The gcd calculation is unchanged. Thus the theorem does not mistakenly forbid every reversal; it identifies the exact first-step freedom. Combining with the unit-lattice construction gives arbitrary long runs with this first reversal as well.

Roots: [prime11 orientation covariance reversal](https://github.com/eliottcassidy2000/math/commit/948c7441c59d2d9a960c73ccf85eb530d323f89f), [compatible marked Pascal refinements](https://github.com/eliottcassidy2000/math/commit/cd99f50a1fb6be27b34c6a8b800b596b1c348f15), [simultaneous physical Smith chamber theorem](https://github.com/eliottcassidy2000/math/blob/44f9a517bddd595081855b1cd773b97a9d9caa76/research/littlewood-physical-chamber-exact-smith-content-saturation.md). The last marked gap carries the needed global orientation memory here. This completes the sharp height law for this finite content-growth family; it remains distinct from ordinary prime Gilbreath or Collatz.
