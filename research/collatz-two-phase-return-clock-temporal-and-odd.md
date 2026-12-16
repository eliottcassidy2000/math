# The Collatz return clock has two coordinates but only one resonant direction

Use the [convergent signed normalization](https://github.com/eliottcassidy2000/math/blob/d8a44dddb4fb657a3fb23226c93aec4a016515a4/research/collatz-signed-return-bohr-test-and-ternary-mantissa.md) on one nonrepeating orbit. Write its kth shortcut state as x_k, its cumulative odd count as o_k, and P_k=2^k x_k/3^o_k. Then P_k→P>0 and
```
log₃ x_k ≡ log₃ P − k log₃2 + ε_k (mod 1)
log₂ x_k ≡ log₂ P + o_k log₂3 + (log₂3) ε_k (mod 1)
```
with ε_k→0. In the base-two reading the relevant clock is odd count, not shortcut time.

In particular the subsequence of **odd states** on any hypothetical nonrepeating signed orbit is Benford in base two: at the successive odd inputs, the counts of previous odd steps are exactly 0,1,2,… up to an additive constant, so the second marginal is one irrational rotation plus vanishing error. No hypothesis on the odd-step density is needed. The corresponding claim for all shortcut times would require control of the multiplicities of each odd clock index; it does not follow from this argument.

For two late visits to the same relative height interval with shortcut gap k and odd-count gap r, put α=log₃2 and β=1/α. Subtract the unwrapped formulas:
```
log₃(x_(t+k)/x_t) = r − αk + ε_(t+k)−ε_t.
```
Hence both phase requirements test the **same** residual r−αk, with the base-two version scaled by β. They cannot be treated as independent tests or multiplied as two Bohr densities. Once log₃ ratio uncertainty plus the carry uncertainty is below 1/2, the first clock determines at most one r for each k. A second independent return restriction would need a genuinely different mark, for example a congruence on the named odd subsequence.

The normalization here is conditional on nonrepetition; it neither establishes such an orbit nor forces its descent.

## Bases on the same logarithmic lattice

Take B=2^u3^v>1 with coprime integers u,v. Set R_j=(o_j log 3−j log 2)/log B; the actual log phase differs from R_j by an asymptotically constant shift. Since u log_B2+v log_B3=1,
```
u R_j ≡ (u o_j+v j) log_B 3 (mod 1),
v R_j ≡ −(u o_j+v j) log_B 2 (mod 1).
```
For integers a,b with au+bv=1, this expresses R_j modulo one as (u o_j+v j)(a log_B3−b log_B2). When u,v are nonnegative and not both zero, the clock u o_j+v j is nondecreasing, but it may skip or repeat integers. Thus the identity does not by itself yield Benford statistics in every mixed base. It explains why two such phase views do not automatically provide independent return tests.

The contemporaneous [three-clock note](https://github.com/eliottcassidy2000/math/blob/3d87c437c462ce17df541f4332317ef30cd5aded/research/collatz-three-clocks-benford-2-3-6.md) independently derives the base-two odd clock and adds the base-six Benford law on full elementary steps. This note's general 2^u3^v relation identifies the one integer clock behind all these dependent phases.
