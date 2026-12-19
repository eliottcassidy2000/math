# Integer report savings are eventually periodic, not just bounded

[Euler's Fourier averaging argument](https://github.com/eliottcassidy2000/math/blob/11b2133b680b27859e21cce583e8e68d01188610/research/euler-gilbreath-translation-invariant-nonlinear-fractional-bound.md) gives the same asymptotic slope for XOR reports and unrestricted Boolean reports on a fixed physical panel, when all translates of every forbidden difference must be separated. In fact **both exact length sequences are eventually affine-periodic with a common period**. Therefore any integer saving from nonlinearity is eventually periodic. It cannot drift or create new gains at arbitrarily large ad hoc distances outside finitely many arithmetic progressions.

Let M be a nonempty finite set of nonzero differences in F₂^n. Denote by L(d) and N(d) the minimum counts of linear and arbitrary binary reports, respectively, that give each pair x,x+m (m∈M) output distance at least d. Repeated reports are permitted. Let the optimal fractional linear cost for unit required distance be λ. This finite rational linear program has an optimal rational solution. Clear its denominators: for some B≥1 it yields a concrete XOR packet of length C=λB and distance at least B.

For either K=L or K=N:
- The fractional lower bound gives K(d)≥λd. For N this is exactly the Fourier bound for translation-averaged report differences.
- Concatenating the length-C packet gives K(d+B)≤K(d)+C. This works in both models and uses the same physical panel.

Consequently for every residue r modulo B the integers K(r+jB)−jC form a nonincreasing sequence bounded below by λr. They eventually stabilize. There are finitely many residues and two cost models, so a single threshold works for all of them. In particular
```
L(d+B)=L(d)+C and N(d+B)=N(d)+C
```
for all sufficiently large d. Their difference is then periodic modulo B. The same proof applies to each fixed admissible support family: allow the same length-C packet only on that support and derive the slope there. It does not justify interchanging a growing panel with the limit.

There is also a uniform elementary bound 0≤L(d)−N(d)<C whenever d is not a multiple of B, since copies of the rational packet give L(d)≤C⌈d/B⌉ while N(d)≥λd. At multiples of B both are exactly C·d/B, so there are infinitely many distances with **no** nonlinearity advantage. This is stronger than equality of limiting slopes but does not give a small universal onset: transient length and the eventual residue table can still require a separate finite analysis.

This concerns translated-pair report budgets on a fixed finite panel. It does not supply measured Gilbreath colors or prove either infinite conjecture.
