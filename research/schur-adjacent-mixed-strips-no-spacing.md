# Adjacent mixed strips: effective depth box T+1, no spacing penalty

Fix a finite set S of odd primes with odd doubling order, and put
```
h_p = ord_p(2),  s_p = v_p(2^h_p−1),
T_p = s_p + max({v_p(h_q): q in S, q ≠ p} union {0}).
```
**Any three consecutive additive-order levels J,J+1,J+2 at p with J≥T_p tile completely, at every fixed tuple of the other levels.** The [previous effective box](https://github.com/eliottcassidy2000/math/commit/65338dc8fb711e5d4be4e2e502106f2bf8d331ec) used spacing T_p, leading to 4T_p−2. The new effective box for **universal sharpness on a fixed support** is 0≤a_p≤T_p+1. This is an implication from the reduced modulus to each larger one, not an effective stabilization cutoff for a nonzero optimal defect.

## Build the adjacent strip

Write D for the product of the fixed other prime powers, with D=1 allowed. At level k use the CRT pair (unit mod p^k, unit mod D). For each k≥T=T_p, reduction identifies the orbit quotient at p^kD with the quotient Q at p^TD. Indeed ord_(p^k)(2)=h_p·p^(k−s_p) and the p-part of ord_D(2) is at most p^(T−s_p). The lcm order grows exactly by p^(k−T), so the doubling group contains the whole p-primary kernel of that reduction. Thus all three levels have the same labeled set Q.

Project Q to the doubling quotient modulo pD. Flipping just the p sign acts freely there: its element has order two and cannot belong to the odd-order doubling subgroup. Choose one label per opposite pair as one sheet and the others as the second sheet. Pull these sheets back to Q. Multiplying the p-coordinate by p^r−1, and leaving the D-coordinate unchanged, gives a permutation S_r of Q interchanging the sheets, for each r=1,2. It need not be a pure sign flip in Q; only its reduction modulo p matters to this sheet assignment.

Let a bottom target be represented by (z,w), with z a unit modulo p^J and w a unit modulo D. First apply the bijective label change (z,w) → (z,w/2) on Q. If the resulting label lies in the first sheet, use r=1; otherwise use r=2. Lift z to a unit z̃ modulo p^(J+r), and use upper inputs
```
(z̃, w/2) and ((p^r−1) z̃, w/2).
```
Their sum is (p^r z̃,w), the exact embedded bottom target. At level J+1 the first inputs exhaust the first sheet and the second inputs exhaust the other, by the bijection S_1. At J+2 the roles reverse, by S_2. This covers every orbit once. No independent choice of local doubling phases or solution of a separate matching instance is needed.

## Consequences and check

Remove the last three levels in one coordinate whenever the lowest removed level is ≥T_p; do so for every fixed tuple of the other coordinates. Repeat in each coordinate. Equivalently, retain a_p<T_p unchanged and otherwise retain T_p−1+((a_p−T_p+1) mod 3). Because the deleted strips are exact, the finite box implies sharpness at all exponent vectors if all tests succeed. Necessity of the box for asserting universal sharpness is immediate. For actual defects, adjoining three levels never increases the number of unmatched orbits once a_p≥T_p−1; the [Dickson antichain argument](https://github.com/eliottcassidy2000/math/commit/7220e3f629700a7e0deb3d227daab0e2f3663279) then also gives the known eventual uniform period three, now without a comparison of two different spacings.

At p=7 and D=127 the joint phase forces T=2; the old sufficient exponent cap at 7 was 6, now it is 3. The [replay](../04-computation/schur_adjacent_mixed_strips.js) constructs all orbit labels and verifies 252 literal triples at heights 2,3,4. It also checks the 73-coordinate with D=7, where selecting sheets by quadratic sign would not work (−1 is a square at 73), and a pure 23 strip.

Archive draws: the [index-two strip](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/schur-index-two-valuation-strip-transfer.md) showed the role of paired input labels; the [negation quotient](https://github.com/eliottcassidy2000/abstract-structures/commit/69dd70b105a29dce21b6e6eabfefd511690d9d99) suggested deciding signs in a projected quotient rather than preserving a full orientation; the [tournament registration comparison](https://github.com/eliottcassidy2000/math/commit/796ec5f17842b25782b2c7973f306f558d407c10) motivated distinguishing what one coarse read guarantees from what the full label must still contain. The theorem concerns finite Schur packing, not prime distribution or a classification of all short routes.
