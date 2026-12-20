# Finite deficit phase atlas: the unit boundary and the capacity tail

Let F_Q(D) be the maximum total lane gain, 0≤D≤Q. The first and final ranges admit exact simple solutions, completing the endpoints of the [adjacent homogeneous comparisons from three lanes onward](https://github.com/eliottcassidy2000/math/blob/c959ad8a63f6b0c6f8218d42afdebf28b7b62832/research/gilbreath-deficit-all-finite-phases.md).

## All totals at most one use a single lane

For 0<D≤1 the unique optimum, up to permutation, is (D,0,…). For D≤s=z*, the ratio Δ(z)/z strictly increases up to s, and weighted averaging over the positive deficits directly proves this. For s<D<1, the [finite reduction](https://github.com/eliottcassidy2000/math/blob/5d78bb7000428e6f5352ad930ad07968007d1f54/research/euler-gilbreath-exact-all-finite-deficit-banks.md), together with c>1/2, implies that any maximizing split has exactly two positive lanes if it has more than one, and its larger lane is at least c. Write its smaller lane as x. As U increases from D to 1 with x held fixed, its gain relative to one lane is

    B(U)=Δ(x)+Δ(U−x)−Δ(U).

The derivative q(U−x)−q(U) is strictly positive because both arguments are in the region where q=Δ' is strictly decreasing. But the [certified strict unit inequality](https://github.com/eliottcassidy2000/math/blob/3028d6bae03c8be4a93b6f0e061850788672dfa1/research/gilbreath-unit-deficit-global-exceptional-branch.md) gives B(1)<0, hence B(D)<0. At D=1 use that same inequality directly with the active count bound. The case Q=1 is immediate.

## Where the remaining comparisons live

* For 1<D≤2s and Q≥2, [exactly two lanes are active](https://github.com/eliottcassidy2000/math/blob/e5d08f67a73920f0d407077e8c5f05ed7e8f2fe3/research/gilbreath-two-lane-global-regime-through-tangent.md). The exceptional branch is unique near 1. The first equal-split switch is [certified inside (1.03315,1.034)](https://github.com/eliottcassidy2000/math/blob/aabfd62afe98a1e9c994a985cf5cd0122dfacb09/research/gilbreath-first-homogeneous-switch-certified-bracket.md); above it equality is unique through 2s. Between the known local exceptional branch and the switch, classification or uniqueness of the unequal maximizing split is not supplied by this atlas.
* For (m−1)s≤D≤ms with 3≤m≤Q, use the exact adjacent homogeneous comparison linked above.
* For Qs≤D≤Q, Jensen applied to the [least concave majorant](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md) forces all Q lanes equal, including the tangent endpoint by its equality case. In particular the two-lane tail remains homogeneous above 2s when the bank has capacity two.

This consolidates the finite Gaussian coefficient optimization, not a statement about primes.
