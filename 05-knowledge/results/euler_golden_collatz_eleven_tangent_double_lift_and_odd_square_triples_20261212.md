# The eleven-cell golden chart: position and return agree at different 11-adic depths

This extends [THM-4592, the golden parity-word chart](https://github.com/eliottcassidy2000/math/commit/d9f3744328b2819ba56d718616dbce8022e9afdf), and distinguishes it from reducing rational states directly. Use the unaccelerated Collatz map with branches 3x+1 and x/2, recording the prescribed parity itinerary when calculating at 11. Work on the two cycles starting at 1/13 and −5, in forward order. Their cycle states are
(1,16,8,4,2)/13 and (−5,−14,−7,−20,−10).
Their golden labels are opposite in phase, and together with zero give all eleven cells. But their direct rational reductions mod 11 are identical at each phase: (6,8,4,2,1). The paired differences are 11/13 times (6,18,9,24,12), so direct reduction mod 121 separates all eleven states. At the mixed-parity phase the shared residue is 4, exactly where 3x+1 and x/2 agree mod 11.

## Exact return comparison

Let φ be the root of φ²−φ−1=0 in Z_11 with φ≡4 mod11; the other root is ψ=1−φ≡8. Center each five-step affine return at the periodic point, retaining its parity itinerary. The positive rational cycle has one odd step and four halvings, giving slope u=3/16. The negative cycle has two odd steps and three halvings, giving slope v=9/8.

The comparison is signed and integral:
- u agrees with φ² modulo 11², and not modulo 11³. Indeed u²−3u+1=121/256 exactly, and φ² is the unique root with its residue 5. The other factor is a unit.
- v agrees with ψ modulo 11, and not modulo 11². Indeed v²−v−1=−55/64 exactly, and ψ is the unique root with its residue 8.
- The golden chart's multiplication by φ and the arithmetic multiplication by 3 generate the same order-five group mod11, but not the same lift at mod121: φ≡37 mod121 and φ⁵≡67, whereas 3⁵−1=242=2·11². In particular their mod121 orders are 55 and 5. This is a literal second-digit obstruction, not a failure of the mod11 chart. The same 11² in the perfect ternary Golay identity 1+11·2+binom(11,2)·4=3⁵ therefore also gives a carry depth on the 3-clock, distinct from the golden lift.

The actual branch-return clocks are explicit at every depth: u⁵≡12 mod121 and v¹⁰≡78 mod121, both one digit from identity. Their orders mod 11^k are 5·11^(k−1) and 10·11^(k−1). This follows by binomial lifting because the first power difference has valuation one. These are normal return actions of marked affine itineraries, not statements about unrestricted 11-adic Collatz dynamics.

## Odd-square bracket and consecutive-leg normals

The [odd-square bracket reading](https://github.com/eliottcassidy2000/math/commit/4e8f39478a1b5b3cddd3c3374d3512f05324569f) singles out primes {2,3,11} whose doubles do not leave their original odd-square bracket. Take the signed endpoint d=2p+ε for ε=±1. Its canonical primitive consecutive-leg triangle is
(d, (d²−1)/2, (d²+1)/2) = (2p+ε,2p(p+ε),2p(p+ε)+1).
For the two Chan–Pak gaps the signs are opposite: p=3 and ε=+1 gives (7,24,25), while p=11 and ε=−1 gives (21,220,221). The former reaches the odd-square boundary 25, while the latter gives 220 (the aliquot/amicable anchor) and hypotenuse 221=13·17. Thus 13, the denominator on the positive Collatz sheet, is an actual factor on the gap-21 triangle. This is an identity and a possible choice of marking, not an equivalence between path-spectrum gaps and a Pythagorean condition.
