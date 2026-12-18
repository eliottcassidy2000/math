# Even the sevenfold-invariant Fano scales are cofinite

Although [width 39 cannot have sevenfold symmetry](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md), **every sufficiently large scale does admit a nonnegative integer transport bank invariant under the marked sevenfold action**. The construction stays on the 508 physical permutations of the known [scale-16 positive seed](https://github.com/eliottcassidy2000/math/blob/ea94c37a9048801111a454f88e2f128d5ec37b26/research/septenary39-cofinite-scale-sixteen-positive-support.md); no extra permutations are required. This strengthens the unrestricted cofinite result by retaining the actual symmetry throughout the integer lift. Repetitions across weighted rows are allowed at higher scales.

## Average over a subgroup of odd order, not over the full group

Write A for the equivariant incidence map from rational weights on the 508 supported permutations to triple transport, and D for the target. The scale-16 certificate yields a signed integral z on that support with Az=D (its binary rank equals rational rank, hence the column lattice is 2-saturated in its rational span; also 16D is in the lattice). Let C₇ be the sevenfold subgroup of the Fano group. The support is a union of full-group orbits and so is invariant under C₇. The integral orbit sum
```
y = Σ_(g in C₇) gz
```
is **sevenfold invariant**, stays on the same support, and satisfies Ay=7D. It need not be nonnegative. If x is the strictly positive scale-16 seed on this support, then **7y−3x** is a signed invariant scale-one lift because 7·7−3·16=1.

Finish by adding a sufficiently large multiple of x to each of the sixteen multiples r(7y−3x), r=0,…,15. Choose one common multiple large enough for all residues. This produces sixteen consecutive nonnegative invariant banks, and adding x translates each by 16 forever. The integral sign repair is separate from the orbit action: it uses a positive bank with the same support, not a fractional average with a different carrier.

## Scope

Exactly the same proof works for **every odd-order subgroup** of the Fano group: its order is coprime to 16. In particular it keeps order-three invariance too, and also any subgroup of order 21. Equivariance alone would not let one impose a subgroup whose order shares a factor of two with the positive seed scale. This does not decide the least positive invariant scale or undo the scale-one sevenfold exclusion. It explains why the obstruction is genuinely tied to small integer multiplicities and not persistent across all scales.
