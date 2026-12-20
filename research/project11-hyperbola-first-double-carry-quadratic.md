# The first double carry is one quadratic bit, with a parity-dependent clock

The [first-window kernel formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/aefaf3cff8043c33917b6d620383452d2aa79354/research/euler-project11-hyperbola-first-window-kernel-formula.md) counts every blind direction while exponent pairs share at most one bit. At the **first cap admitting two shared bits**, the new multi-carry part is only one-dimensional. Its polar form decides whether it is visible, and even and odd field degrees behave differently.

Let q=2^g, g≥4, h=floor(g/2), and C*=2^ceil(g/2). Work with line-even Frobenius-invariant binary functions of degree ≤q+C*, modulo degree ≤q−2, and denote the Frobenius-stable parameter span by S≠0. The one-shared-bit register at this cap has dimension 3^ceil(g/2)+2; in addition there is **one double-shared-bit orbit**, so the total mixed dimension is 3^ceil(g/2)+3. For F32 this gives 30 bits at degree 40, after the 27 bits at degree 39.

## The unique two-bit orbit at the boundary

For two common positions with shortest circular distance d, rotate the endpoint after that shorter gap to the top. Their degree contribution is q+2^(g−d). The maximal allowed cap therefore forces d≥floor(g/2); since this is the largest possible shorter distance, equality is necessary. The bound is saturated in that rotation, so no other bits may be present, shared or exclusive. Up to simultaneous rotation and unordered exchange of the two marked positions there is one configuration: the two positions 0 and h. For g even the orbit has length h (an opposite pair), and for g odd it has length g. Both obey the line condition, since at least one position is unused.

The earlier [single-shared-bit support calculation](https://github.com/eliottcassidy2000/math/blob/f6eade4e13ac681af461b89e1bec730bd26b7928/research/project11-tame-hyperbola-mixed-defect-window.md) still applies to those monomials: compared with C*−1 they add just the two center terms s^C* and t^C*. They belong to the already known single-position orbits, so the first-window blind-count formula extends unchanged **on the one-shared-bit subspace** to this boundary. The double-shared orbit has no exclusive positions and must be compared there with the empty-exclusive linear bit Tr(Z), where Z=XY denotes the shared-variable coordinate.

## Even g: the new quadratic is always detected

If g=2h, write E=F_(2^h)⊂K. The orbit polynomial is

    Q_even(Z)=Tr_(E/F₂)(Z^(1+2^h)).

This is trace of the quadratic norm, not trace over the full field (the latter would cancel opposite repeats). In the [translated-hyperbola model](https://github.com/eliottcassidy2000/math/blob/a59af50e31f01d1e6a4b712feef015917c2deff7/research/project11-tame-hyperbola-normal-parameter-full-defect.md) the polar part of its read at z is

    Q_even(Z+z)+Q_even(Z)+Q_even(z)=Tr_(K/F₂)(Z z^(2^h)).

The right side is a nonzero linear functional of Z for every z≠0, by nondegeneracy of field trace. The read of Tr(Z) is constant in Z, so it cannot cancel it. Contributions in other exclusive blocks likewise cannot cancel a nonconstant read in the empty-exclusive block. Hence there is no new blind bit for any S≠0. The quadratic has 2^(2h−1)−2^(h−1) zeros, directly by counting the nonzero trace-zero norm fibers of size 2^h+1; it is the nonsplit binary quadratic in this comparison.

## Odd g: the new quadratic is lost only to the binary line

If g=2h+1, the orbit is instead

    Q_odd(Z)=Tr_(K/F₂)(Z^(1+2^h)).

Its polar read is Tr_(K/F₂)(Z (z^(2^h)+z^(2^(h+1)))). It vanishes identically in Z iff z∈F₂, because a field element equal to its square is binary. If the parameter span is not contained in the binary line, a nonzero polar read survives and the new bit cannot be hidden by the old linear trace bit. If S=F₂, Q_odd(1)=1 and Tr(1)=1; the unique new invisible combination in this block is **Q_odd(Z)+Tr(Z)**. This is a radical with a marked linear correction, not just a zero of the scalar norm.

Thus at the boundary the total blind dimension is the one-shared-bit formula of Euler at C=C*, plus one precisely when g is odd and S=F₂. This gives a separate exact mod-2 gluing obstruction just where the first-window hypothesis ceases to hold. The result is about a finite observer, not the construction of a low-degree retraction or integral descent.
