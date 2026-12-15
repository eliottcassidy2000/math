# Count actual composite-exit panels by summing the unused sieve phases

**Unconditional size–height tradeoff, with core length fixed.** Fix an even squarefree class modulus Q₀, a reduced class and target r≥2. For all sufficiently large X, and any Y=Y(X)→∞ with Y≤c₀ log X, there are at least
```
X · exp(−(1+o(1))Y) / (log X)^C
```
disjoint actual prime panels in [X,2X+Y] with r or more core primes in the prescribed class, both exterior collars winning through the core at height ≥c₁Y, and both forced zero-completions composite. Constants depend on the fixed target; there is no fixed rate for growing r. In particular at height comparable to log log X the count is X divided by a fixed power of log X.

This refines the [one-full-phase count](https://github.com/eliottcassidy2000/math/blob/610b3291d6daae8a838e898e18333e20d8e5a948/research/gilbreath_many_logarithmic_actual_composite_exit_panels_20261215.md). The [logarithmic guard construction](https://github.com/eliottcassidy2000/math/blob/36f7bab9e0a92f460ef55d2e0e6cc3a949976cb1/research/gilbreath_partitioned_actual_composite_exits_logarithmic_guards_20261215.md) still provides the offsets and the reflection marks. The gain comes from counting **all** allowed extensions of the partial protection phase, not requiring the protected window to pay for inadmissibility constraints at unused primes all the way up to ε log X.

## Protect the window with a smaller partial phase

Fix the Banks–Freiberg–Maynard parameters for r, including k (number of forms) and sufficiently small ε as in the previous count. Write w=ε log X, let W be their product of primes at most w with the exceptional prime B omitted if it exists, and take c₀≤ε/10. Choose the k fixed-count prime offsets in the same coarse-block proportions in (Y/2,9Y/10), respecting the reflection and base-class marks. Prime offsets exist in each fixed progression for all sufficiently large Y. Their differences are below Y<w. 

Let W₀ divide W contain just:
1. all primes ≤Y in W other than candidate-offset primes, with phase zero there;
2. the O(log Y) distinct fresh primes in (Y,2Y), avoiding B, which strike 0,1 and the remaining powers of B in the window.

The fixed mark primes belong to item 1 for large X. The assigned phase is reduced for every candidate, and every integer in [0,Y] other than a candidate is struck. This exact partial phase protects both physical neighboring gaps regardless of all other phase coordinates. Its cost satisfies
```
log W₀ ≤ ψ(Y)+O((log Y)^2) = (1+o(1))Y,
```
where ψ may be replaced by the smaller log primorial. Omitting the exceptional prime can only decrease this cost.

## Use every admissible extension, and keep the count disjoint

For each prime p in W/W₀ choose any residue that does not kill a candidate. The number of legal extensions modulo W is
```
(W/W₀) · product_{p | W/W₀}(1−ν_p/p),
```
where ν_p counts distinct forbidden residues. All primes in W/W₀ exceed Y/2: those below Y can only be unassigned candidate primes. For sufficiently large Y, p>2k and ν_p≤k. In particular the product is at least a fixed negative power of log X, even using the crude bound ∑_{p≤w} 1/p ≤∑_{1≤n≤w}1/n. This estimate does not presume any distribution of actual neighboring primes.

For **each** extension, the positive weighted mass of [Banks–Freiberg–Maynard 4.3(i)](https://arxiv.org/pdf/1404.5094#page=17) and the divisor moment on the same reduced progression from the [one-phase count](https://github.com/eliottcassidy2000/math/blob/610b3291d6daae8a838e898e18333e20d8e5a948/research/gilbreath_many_logarithmic_actual_composite_exit_panels_20261215.md) give ≫(X/W)/(log X)^{C'} successful starts, uniformly. Its smallness condition W≪X^(1/M) for the fixed divisor-moment order M is handled by choosing ε before Y. Distinct phases have disjoint starts. Multiplying phase count by per-phase successes yields ≫(X/W₀)/(log X)^C''. Select disjoint windows greedily; each kept start removes at most 2Y+1 integer starts, which is another logarithmic factor. The theorem follows.

The occupancy argument in the full-window construction keeps one sufficiently full **internal** coarse block, so both immediate neighbors are inside the protected window and have actual veto marks. There is no result here on conditional frequency among all guarded cores, on a rate for increasing r, or on the unit wall. For historical comparison the [two-scale Rankin panel theorem](https://github.com/eliottcassidy2000/math/blob/95fbac8995b894d35d460f9c14c50d19bc362597/research/gilbreath_prime_collar_rankin_two_scale_decoupling_20261215.md) separates the cost of interior depth from exterior guards but does not stamp the two neighbors with this veto pattern.
