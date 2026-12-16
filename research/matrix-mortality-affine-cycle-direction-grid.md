# Mixed affine returns are decidable under cycle, not letter, direction tests

This extends [Euler's two-ended rational grid](https://github.com/eliottcassidy2000/math/blob/46514ee1de1ea1b93fbfc9bf27461e8e19019061/research/matrix-mortality-two-ended-rational-grid-and-quadratic-torus.md) to regular languages whose legal words can contain genuine contractions and genuine expansions, and whose letters can use the same primes in numerators and denominators.

Take a finite directed automaton with rational affine maps f_e(x)=a_e x+b_e, a_e≠0, on edges. Ask whether some path sends a marked rational start s at a marked vertex to a marked rational target t at a marked vertex. Trim to vertices on a possible start-to-target path. For a cycle γ write a(γ)=∏a_e over γ.

Assume:
1. At the real place all directed cycles satisfy |a(γ)|>1, or they all satisfy |a(γ)|<1.
2. At each prime p, one can choose either all v_p(a(γ))≥0 or all v_p(a(γ))≤0 for the directed cycles at that prime. The choice can differ from prime to prime, and zero cycles are allowed.

**Then the reachability question is decidable by a finite exact graph.** The conditions themselves are decidable: it suffices to inspect simple cycles, and it suffices to inspect primes occurring in the finitely many slope numerators and denominators.

## Local bounds on the same intermediate rational point

For each p choose the forward automaton if all cycle valuations are nonnegative and otherwise the reverse automaton, with inverse affine edge maps. Start from the corresponding endpoint. Let m_p≤0 be the minimum total slope valuation over simple paths in that oriented automaton, including the empty path. Erasing a closed walk of nonnegative slope valuation cannot increase the valuation of a path. Therefore every product of slopes along an arbitrary path, and along any suffix of it, has p-valuation ≥m_p.

Expand the successive affine composition as one endpoint term and translated terms, each translation followed by a slope product along a suffix. Every term has valuation at least
```
m_p + min(0, v_p(oriented endpoint), min_e v_p(oriented b_e)).
```
The ultrametric inequality gives the same lower bound for each intermediate x on a successful path. At primes not occurring in the endpoint or edge data the bound is zero. Multiplying the requisite prime powers thus gives an explicitly computable single denominator D; all successful paths live in (1/D)Z.

At infinity orient the automaton so all simple cycle products have absolute value <1. Choose a rational ρ in (0,1) with |a(γ)|≤ρ^{length(γ)} for every simple cycle (acyclic graphs allow any such ρ). Define C≥1 as the maximum of |a(π)|ρ^{-length(π)} over simple paths, including the empty path. Remove simple cycles to see that the slope product on every path of length n is at most Cρ^n. Let B be the maximum absolute translation in this orientation and u its initial endpoint. The same affine expansion now gives
```
|x| ≤ C|u| + CB/(1−ρ).
```
Every successful trajectory is confined to the intersection of these denominator and real bounds, whichever endpoints furnished them. Search the resulting finite graph on (automaton state, rational point), with only exact affine edges; it finds a path iff there is one. Purely graph-level compactness is not used as an exit algorithm.

## Strict extension and Collatz scope

At state A allow the loop x↦3x+1. Between A and B permit the step x↦(x+1)/6 from A to B and x↦12x+1 back. At A the two full returns are x↦3x+1 and x↦2x+3. The real cycle gains exceed one; the net valuations of each cycle are nonnegative. Nevertheless a single edge contracts and both 2 and 3 occur on both sides of the slope fractions. For example, the successful path 0→1/6→3→10 is retained by the two-sided grid. The original edgewise assumptions reject this presentation.

For shortcut Collatz this supplies an exact decision method on constrained sublanguages whose real cycle slopes all lie strictly on one side of 1; different edges can still have 1/2 and 3/2. For example one can concatenate the parity blocks 1110 and 1 at a ledger state (cycle slopes 27/16 and 3/2), imposing the exact parity predicates as edge filters in the finite graph. The full one-state automaton admits cycles of opposite real directions, and is not covered. On a rational line in a matrix mortality model, the theorem decides the corresponding regular-language seam, not arbitrary low-cell mortality.

The shared move with the [integral smoothing flag](https://github.com/eliottcassidy2000/math/blob/797ddb078e144093a193a728ad87b7de005ef03a/research/smoothings-integral-marked-flags-one-global-gauge.md) is to combine observations on one marked lift. Here the new quantitative ingredient is the product bound after erasing cycles, not the qualitative agreement of reductions.
