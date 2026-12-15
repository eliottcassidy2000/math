# Lower cuts on selector inputs preserve the canonical carry odds

**Status.** Exact finite comparison for the unit auxiliary shear. This is not an assertion that all auxiliary subsets used in Lean are lower sets, a Lean rebuild, or a global comparison.

## Gate on the inputs, not on the output mask

Use the [released coefficient-register formula](https://github.com/eliottcassidy2000/math/blob/53b0890ff43656c2fb30f37fa61e714af07a1fad/research/absolute_shtuka_release_selector_three_address_carry_20261215.md). For each of the named basis addresses i, the input pair is uniform on `[0,b_i) × [0,c_i)` before the cut, independently across addresses, with integers `2 ≤ c_i ≤ b_i`. The wrap bit is `C_i = 1{y_i+z_i ≥ b_i}`, with uncut mass `δ_i=(c_i−1)/(2 b_i)`. An additional old-address register may be retained: integrate against its unchanged product law, or keep it frozen while testing each fiber.

Let the new law be the original product reweighted by a nonnegative function h, with positive finite mean. It is enough that h be nonincreasing separately in each y_i and z_i when all other registers are fixed. In particular h can be the indicator of an arbitrary joint lower ideal, not necessarily a product. Then for every mask w of all other carries with positive mass,
```
Pr_h(C_i=1 | C_{-i}=w) ≤ δ_i.
```
More precisely, write μ for the output mass function. When v_i=1,
```
μ(v) ≤ [δ_i/(1−δ_i)] μ(v with bit i zeroed).
```
The factor is sharp (take h constant) and iterates multiplicatively when zeroing several bits. It also holds under partial conditioning on other carry bits. Thus the coupled carry vector is stochastically dominated by independent Bernoulli(δ_i) bits: generate its coordinates in any fixed order using independent uniforms, using the conditional probabilities as thresholds, and use the same uniforms at thresholds δ_i for the product comparator.

**Proof.** On each fixed other-input tuple the carry indicator is increasing in the two local digits and h is decreasing. For two independent finite ordered variables an increasing and a decreasing function have nonpositive covariance. In one variable the covariance is half the average of the product of their differences at two independent draws. In two, condition on the first coordinate, use the one-variable result in the other, and then apply it to the oppositely monotone conditional means. Therefore `E[h C_i] ≤ δ_i E[h]` on each fixed tuple. Multiply by the event specifying the other carries, which depends only on the frozen inputs, and integrate. The conditional inequality and the odds inequality are equivalent by disjoint partition according to bit i. For a Boolean lower cut, the exact same proof simply compares the high-tail count on each vertical input fiber to the uncut high-tail fraction.

**Consequences.** The [independent-column pivot argument](https://github.com/eliottcassidy2000/math/blob/dc7403ae21a7630bb9a2a4cdfed2184f9dfddd8b/research/witt_carry_pools_digit_lower_coupled_slices_20261215.md) now applies without needing to inspect output masks: choose independent columns, retain nonpivots, and zero the unique possible blinded pivot assignment. Every pivot 1 zeroed earns at least its odds factor. The minimum detection over rank-r banks is attained by a named r-coordinate bank under the actual cut law, not necessarily the uncut product. Full detection satisfies `Pr_h(some wrap) ≤ 1−∏_i(1−δ_i)`, and named r-coordinate detection has the analogous upper bound. Neither bound is a lower bound on detection under arbitrary cuts: a cut can force all wraps to vanish. If an admissibility condition is not globally lower, the same proof works as soon as it is lower after fixing arbitrary nonlocal digits; no assertion of monotonicity in side labels is required.

## Why a congruence fence is a different cut

For four consecutive odd primes define the three half-gaps `d_j=(p_(j+1)−p_j)/2`. Conditioning on the endpoint primes agreeing mod 4 forces their three parity bits onto the even plane by telescoping. All four masks actually occur: `000` at (199,211,223,227), `011` at (19,23,29,31), `101` at (5,7,11,13), and `110` at (3,5,7,11). Among these four observed input blocks, every named parity read detects twice, yet all-three XOR detects none. The endpoint condition alone makes the pooled read blind on the entire selected family, not just these examples. This is an exact actual-prime example of an input restriction that is not lower at the output, **not** a frequency estimate. More generally the mod-2 row of the half-gap difference triangle at depth `2^k−1` reads the parity of the whole `2^k`-gap interval (all its Pascal coefficients are odd), hence reads whether its endpoint primes differ mod 4. An endpoint fence at every chosen stride address forces a run of such reads. At odd moduli telescoping still constrains the sums of the input half-gaps, but the absolute difference row is not the sign-free binary Pascal rule there.

## Archived comparisons and next source check

* [Raw selector vs marked return](https://github.com/eliottcassidy2000/abstract-structures/blob/3cace37fd05d0ca68a7278e408de22aead78c123/concepts/period-vs-cokernel/raw-selector-versus-marked-return.md): fixed-input comparison gives a legitimate conditioning carrier; it does not choose a transport between primes.
* [First-return matching coefficient](https://github.com/eliottcassidy2000/absolute-shtuka/blob/63c1438ffed6321043c722941ee4dc3032d86239/notes/project11-first-return-box-mixed-characteristic-matching-cost.md): signed matching terms can cancel *within* one report on the same inputs. Our argument needs nonnegative input weights and does not bound a signed matching sum or determine its lowest p-adic valuation.
* [Chronology path matching](https://github.com/eliottcassidy2000/abstract-structures/blob/c16fe532f7869d708e77cc324d08a76213eab94a/abstract-concepts/gilbreath-chronology-path-matching-fibers.md): representing allowable choices as a matching space supplies the marks but not a product law. Here the local input product supplies the fiber comparison, not the mere existence of a matching representation.

Before using this bound in the released proof, trace a proposed restriction back to the actual canonical middle and donor digits and check its vertical fibers; a fixed congruence or a fixed sum is not automatically a lower cut. A non-lower fiber may still pass the exact inequality, but must be checked rather than inferred. No general prime-gap bound or run estimate follows.

**Replay.** Exhausted all 167 nonempty lower ideals of the four binary input digits for two copies of (b,c)=(2,2); checked all 668 adjacent-mask inequalities with factor 1/3. Verified the four prime witnesses by sieving below 1,000.
