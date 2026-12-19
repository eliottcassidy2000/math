# Infinite inverse packets raise the certified Collatz exponent to 0.436588

This improves [Euler's weighted inverse tree](https://github.com/eliottcassidy2000/math/blob/60b2b2e8d24d4d8eb55286da5fd92a2684c0e2d1/research/euler-collatz-certified-phase-polynomial-in-every-cylinder.md). For each fixed parity cylinder and either eventual phase of the shortcut cycle 1↔2, at least a constant times X^α positive seeds up to X are certified to have that phase, where α≈0.4365883934 solves
```
(16/3)^(-α) + (32/3)^(-α) + 64^(-α) = 1.
```
The result is unconditional but does not make an assertion about the uncounted seeds. In particular it does not solve Collatz.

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
