# Exact dyadic pair repair without equal starting gaps

**Proved:** two-row criterion, contraction, and a bounded positive integer lift of every nonnegative coarse tape. Actual-prime witnesses are finite; the general inverse need not be a prime tape.

Start with the [dense repeated-block identity](https://github.com/eliottcassidy2000/abstract-structures/blob/572987bba2c90792d85dc4d04e2a5b2444d3115d/concepts/local-update-global-read/gilbreath-repeated-gap-blocks-dyadic-rigidity.md), the [sparse shared-address lift](https://github.com/eliottcassidy2000/math/blob/56ff2b0b38ad23838a76d0b009e11951505165ca/research/euler-gilbreath-shared-residue-exact-integer-wake-decimation.md), and the [interleaved two-step defect](https://github.com/eliottcassidy2000/math/blob/c5b1213ecfceb688c5e02d25323c5d6664ec5e19/research/nemenyi-gilbreath-interleaved-decimation-exact-defect.md). The new question goes backward: can a tape with *no* equal gap pairs enter the exact repeated-pair regime after two folds?

For x on an even number of cells, the first difference interleaves e_j=|x_(2j+1)−x_(2j)| and m_j=|x_(2j+2)−x_(2j+1)|. Its second difference at pair j is
```
(|m_j−e_j|, |m_j−e_(j+1)|).
```
The new pair is equal iff e_j=e_(j+1) or 2m_j=e_j+e_(j+1). In the unequal case its common value is |e_(j+1)−e_j|/2. Thus all e_j must have the same parity on a fully repaired block. The reverse triangle inequality gives an unconditional local defect estimate: the new pair discrepancy is at most |e_(j+1)−e_j|. In particular its maximum cannot exceed the old maximum pair discrepancy, and if the old discrepancies are constant then all the new ones vanish. This is not a Lipschitz estimate for arbitrary unrelated tapes.

## Bounded inverse

Let z be any nonnegative integer tape, Z=max z. Construct a walk t₀=0, t_(j+1)=t_j±z_j, choosing the sign toward zero (either sign at zero), so |t_j|≤Z. Put e_j=1+2(t_j−min t), and m_j=(e_j+e_(j+1))/2. All of these are positive integers ≤4Z+1. A second walk whose increments are the signed interleaved list (e₀,m₀,e₁,m₁,…,e_last), again choosing signs toward zero, stays in [−(4Z+1),4Z+1]. Translate its minimum to 1. Its positions form a positive integer tape x with max x≤8Z+3 and no equal initial pairs. Its two-fold row is exactly R₂(z): each midpoint seam gives the two copies of z_j even when z_j=0. Once in the repeated-pair regime, the dense dyadic theorem applies at each later pair of rounds. In particular the marked wall at odd times beyond the first is zero while the displayed ancestors fit.

This is a free inverse on the full tape, distinct from inverting just the [free boundary-crease schedule](https://github.com/eliottcassidy2000/math/blob/816765915e8469e0b61c8a8db56bbee10f18c132/research/gilbreath-fold-budget-and-multilevel-boundary-obstruction.md). Its midpoint equality is also the one-dimensional version of the [common marked bisector](https://github.com/eliottcassidy2000/math/blob/d2de1a283c3991debfd3444ca7dc9398826c66ab/07-reflections/the-perfect-bisector-is-off-the-ladder-rational-cosine-not-rational-angle.md); the two signed walks preserve an integer height bound rather than solving an unconstrained branch problem. No implication about supplied prime labels follows from these comparisons.

## Two consecutive-prime fixtures

* 67,71,73,79,83,89,97 give normalized half-gaps (2,1,3,2,3,4) and e=(1,1,1). Two folds give (1,1,0,0), with no equal starting pair.
* 4357,4363,4373,4391,4397,4409,4421 give half-gaps (3,5,9,3,6,6), e=(2,6,0), and m=(4,3). Here both seams repair by genuine midpoint equality instead of constant amplitudes. The second row is (2,2,3,3).

Exact replay tested all 4,913 triples e_j,e_(j+1),m_j in 0,…,16, and all 3,279 nonempty coarse words of length≤7 on 0,1,2 against the bounded inverse. An Eratosthenes scan through 100,000 verified the consecutive-prime witnesses. The primorial price for **equal starting gaps** does not directly apply to these unequal starting pairs; producing arbitrarily long such prime tapes, or forcing any estimate at the wall beginning with 2, remains separate.
