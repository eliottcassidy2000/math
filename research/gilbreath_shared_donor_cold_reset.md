# A cold run does not reset a shared Gilbreath donor

Write D for adjacent absolute difference, and normalize prime gaps by two. A *cold reset* would replace the compatibility relation between two hot packet exits by the Cartesian product of their separate feasible heights after observing the intervening cold stretch. This is already false on actual consecutive-prime windows.

| Consecutive primes | Half-gap word | D² of the word |
|---|---|---|
| 2963, 2969, 2971, 2999, 3001, 3011 | (3,1,14,1,5) | (11,0,9) |
| 17573, 17579, 17581, 17597, 17599, 17609 | (3,1,8,1,5) | (5,0,3) |

The sole varying half-gap z is shared by both dependency cones. Its residue mod 6 agrees in the two windows, as does the whole exact cold run at the observed row. On the branch z≥5 the fold is exactly (z−3,0,z−5). In particular the two hot exits have difference two over the entire branch. If the supplied heights are merely both ≥2, the same branch is forced under the marked outer gaps and z>0: the z=1,…,4 outputs have at least one end below two. Independent reset predicts the hybrids (11,0,3) and (5,0,9); their apices would be 8 and 4, while the true common apex is 2. This does not refute any asserted conjecture about the leading column.

## Arbitrarily wide exact cold runs in the free-input model

Let t=2^k, k≥1. Take the length-(2t+1) row of ones and add A≥2 to its central entry (index t). The depth-t row is (A,0,…,0,A). Indeed the first difference takes values only in {0,A}; on subsequent rows, dividing by A turns adjacent absolute difference into XOR. Equivalently the coefficient of the central pulse in the t-fold rule is the binomial coefficient reduced mod 2. Since (1+X)^t=1+X^t in characteristic two, only the two endpoints survive. This is the Lucas/Sierpiński picture, but the surviving amplitude A remains an exact integer, not an XOR bit.

Thus no reset criterion based only on exact cold cells in that row, their length, and *any preassigned modulus* for the donor or the endpoint heights suffices: take distinct A,B≥2 in the same residue class for the modulus. Every synthetic input is positive, and the true exit pairs lie on the diagonal, whereas a reset permits (A,B). Spanning the two endpoints with t further folds gives 0 on each genuine pair and |A−B| on the predicted hybrid. Two pulses only meet at that final comparison, so the claim about the apex requires no rule about signs outside this patch. These large dyadic examples are synthetic, not claims that the same words occur in consecutive primes.

## What to carry

Keep a marked shared source, or the smaller relation it determines on the two exits. For the actual two-prime examples, retaining the single relation L−R=2 settles the apex without learning z. In the synthetic case L=R is enough. More generally, for one shared scalar with all other inputs fixed, split its range only at zeros of a comparison difference. All current values are affine on each such interval; an exact cold read intersects the allowed scalar set, rather than allowing independent new copies of that scalar on either side. If the two packet cones have independent private inputs, condition on the same overlap assignment first, form the product there, and only then take the union across its allowable assignments. A safe Cartesian reset needs equality of that union with the product of its marginal sets, not a run-length threshold.

Compare the [right-edge synchronization test](https://github.com/eliottcassidy2000/math/commit/cd504cf0916937946d54c60a4113a17377f2a162): there the whole retained boundary state merges, which makes equality stable under the *same* continuation. A cold line alone gives no such merger. The [finite replay](https://github.com/eliottcassidy2000/math/blob/9ccbae18f1628abae1f14bdd3ff0405b30062981/research/replays/gilbreath_shared_donor_cold_reset.js) confirms both consecutive-prime windows by sieve and 32 dyadic examples.
