# Certified Collatz phases in every dyadic cylinder

This improves [Euler's weighted inverse tree](https://github.com/eliottcassidy2000/math/blob/60b2b2e8d24d4d8eb55286da5fd92a2684c0e2d1/research/euler-collatz-certified-phase-polynomial-in-every-cylinder.md). For each fixed parity cylinder and either eventual phase of the shortcut cycle 1↔2, at least a constant times X^α positive seeds up to X are certified to have that phase, where α≈0.4365883934 solves
```
(16/3)^(-α) + (32/3)^(-α) + 64^(-α) = 1.
```
This first bound has a short elementary proof; the final section transfers the stronger published 0.84 exponent without loss. Neither bound makes an assertion about the uncounted seeds. In particular it does not solve Collatz.

## All packets and a two-state weight

Work in the positive odd inverse tree rooted at 5 as in Euler's proof. An odd unit y has two legal odd-unit children (2^a y−1)/3 in each packet of six consecutive positive exponents. They have opposite classes modulo 3, and these classes recur in the same order in every packet because 2^6≡1 mod 9. For parent type 1 (y≡1 mod 3), the two ordered exponents in the first packet are bounded by 4 and 6, respectively. For type 2 the bounds are 3 and 5. In packet number l starting with zero the bounds increase by 6l.

Give the edges artificial height multipliers c, equal to 64^l times (16/3,64/3) for type 1 and times (8/3,32/3) for type 2, in child order. The true child is no higher than c times the parent. Give types 1,2 respective potentials h_1=1,h_2=2^α. At any type-1 parent, the sum of c^(−α)h_child is minimized when the larger child potential goes with the smaller weight, namely the larger multiplier. Its ratio to h_parent is therefore at least
```
[(16/3)^(-α) + 2^α (64/3)^(-α)] / [1−64^(-α)] = 1.
```
At a type-2 parent each weight is 2^α times the corresponding type-1 weight, precisely canceled by the parent potential. Thus the same lower bound applies. Normalize by the actual outgoing sum to get probabilities. The probability of any path from the root to v is at most W(v)^(−α) h(v)/h(root), where W is the product of its artificial multipliers, by cancellation of the potentials.

## Stop without losing the exponent to unbounded children

Stop at the first vertex with W≥R. Every multiplier exceeds one uniformly, so the stopping depth is bounded for fixed R, even though branching is infinite. Conditional on stopping from any particular parent, in each of its two child sequences the first crossing edge lands at W_child≤64 R: its first-packet multiplier is at most 64/3, and consecutive packets grow by 64. Every later crossing in that same sequence has geometric probability ratio 64^(−α), since the child potential is unchanged. Hence conditional on a crossing, probability at least 1−64^(−α) lands below 64R. Summing over the stopping parents gives that same lower bound on the total mass of such leaves. Each leaf has probability at most 2^α R^(−α), so there are Ω(R^α) distinct leaves whose true heights are at most 320R. The odd inverse paths are genuine and have no duplicate nodes because forward parents are unique and the root 5 is not on an odd cycle.

## Transfer the count to both named phases

Euler's phase adjustment applies without thinning: one more legal odd inverse step in the first packet lets one choose the child's residue mod 3, independently of its phase increment, which is fixed by the parent. Thus the sum of phase and mod-3 unit bit can be set as desired at bounded height cost. After a fixed parity prefix with s odd steps, the possible outputs lie in one class modulo 3^s; if s>0 it is a unit class. Multiply each selected odd leaf by the right power of 2 in a fixed bounded window to meet that class. The parity of the chosen exponent is determined by the leaf's mod-3 bit, which is why the adjusted phase gives either desired phase. Distinct leaves retain distinct odd parts, so this transfers the full lower bound into every named cylinder. When s=0 the exponent can simply be chosen by its parity.

## Transfer the stronger published 0.84 bound without losing an exponent

The elementary packet proof is not the best numerical bound available from existing predecessor counting. [Krasikov–Lagarias](https://arxiv.org/abs/math/0205002) prove that at least X^0.84 starts up to X reach a fixed positive unit such as 5, for sufficiently large X. Their count can be transported to **both phases in every fixed cylinder with bounded multiplicity and bounded height distortion**, so 0.84 holds there too. The key is to retain, rather than discard, the initial dyadic valuation.

First change every counted start into a unit mod 3 at constant multiplicity. Leave units alone. Otherwise write n=2^k q with q odd and divisible by 3. Put y=(3q+1)/2, a unit which still reaches 5, and choose an a in 1,...,6 so that z=(2^a y−1)/3 is an odd positive unit. This uses only the same cyclic mod-9 check on y; it does not require y to be odd. Send n to 2^k z. The new height is at most a fixed multiple of n. Its dyadic valuation recovers k, and for each of the six possible a, z recovers y and q uniquely. Thus at most seven source seeds give any one output, even when units left unchanged are included.

Next write any resulting unit as 2^k q with q an odd unit. As before, choose one legal odd child z in the first packet to select the desired twisted phase. The forward odd map recovers q from z. For the fixed prefix choose the exponent e putting 2^e z in the required mod-3^s output class, but now choose e from a fixed bounded window **starting at k+K**, not a window independent of k. Take K large enough to make the cylinder seed positive. When s=0 use an interval of length two for the desired phase. In all cases e−k is bounded by a constant depending only on the cylinder. The final output determines z as its odd part and e as its dyadic valuation. There are only a bounded number of old k consistent with that e; q is already recovered. This proves the bounded-multiplicity transfer and the full Ω(X^0.84) bound for each named phase, with constants depending on the prefix. The uncounted positive integers remain outside the assertion.
