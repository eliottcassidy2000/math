# Consecutive-prime cones with a prescribed endpoint phase and unit digits

This strengthens the [valuation-only sublist theorem](gilbreath-actual-prime-runs-prescribed-monotone-valuation-sublists.md). It concerns translated local cones among true consecutive primes, not the wall anchored at 2.

Fix a desired cone depth and width, a modulus Q and a reduced residue r modulo Q, and finitely many marked primes p with precisions s_p ≥ 1. In a sufficiently large candidate list choose valuations e_p(j) with e_p(j+1) ≥ e_p(j)+s_p, and freely specify units u_p(j) mod p^{s_p}. Require v_p(2)+e_p(j) ≥ v_p(Q). Then infinitely many consecutive-prime blocks, all primes congruent to r mod Q, use one fixed selected sublist j_0 < j_1 < … of the candidates. On a row of increasingly sized half-gap differences the cell t levels below half-gap i has valuation e_p(j_i), with normalized unit (-1)^{t+1}u_p(j_i) mod p^{s_p}. In a reflected decreasing cone the same reports occur in reverse order at every level, so the marked rightmost column keeps the *same* selected unit address throughout, with a predictable alternating sign. The absolute endpoint prime phase r is independent of the prescribed unit data. The theorem does not choose the selected labels, so to force a particular unit at the right-edge address use that unit at every candidate.

## Construction

Enlarge Q to include 2 if needed and extend r to be odd. Choose a positive r_0 in that class. Use the forms Qx+r_0+2b_j. CRT lets us choose each b_j in one progression satisfying:
- b_j ≡ p^{e_p(j)}u_p(j) mod p^{e_p(j)+s_p} at marked primes;
- 2b_j ≡ 0 mod Q;
- b_j ≡ 0 mod every prime ≤ the number of candidates, outside Q and the marked primes.

At marked odd primes outside Q, impose e_p(j) ≥ 1 if necessary for this simplified construction. All these constraints are compatible and we can choose positive b_j growing by a factor greater than depth+3. All intercepts coincide at primes at most the list size; at larger primes not dividing Q, fewer than p classes are occupied. Primes dividing Q don't divide any intercept. This is the admissibility and coprimality needed by [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/pdf/1311.7003#page=2). For the reflected case use Qx+r_0−2b_j; the same checks apply. If positive intercepts are desired in the reflected family, increase r_0 by a multiple of Q after choosing the b_j.

The geometric growth gives successive half-gap ratios > depth+2, so taking differences preserves positivity and increasing order through the displayed depth: a row with ratio at least R>2 yields one with ratio >R−1. Thus row t, cell i is the ordinary (t+1)st forward difference of the selected b's there. Its leftmost coefficient is (-1)^{t+1}; all other b's vanish modulo p^{e_p(j_i)+s_p}. This proves both reports, including the unit and its sign, even though the prime theorem chooses an unknown sublist. Reflection commutes with absolute differences and turns the persistent leftmost address into the rightmost one.

## What this rules out

No criterion using only a fixed phase of the terminal prime and finitely many fixed-precision normalized units can ban every arbitrarily long translated monotone high-divisibility cone. In particular a painted Gilbreath tile can retain its exact leading digits and still realize these cones on actual consecutive-prime tapes. To control the prime-2 wall, one still needs the phase of the *incoming difference state* (or a proof of its reachability), not merely the residue of the terminal prime.

## Exact finite replay

The companion JavaScript checks all nontrivial sublists of nine CRT offsets through depth four at primes 2,3,5: 4,539 cells. The analytic theorem, not the replay, supplies infinitely many true consecutive-prime occurrences.
