# Central pressure moments give an intrinsic integral descent ideal

[Shannon's marked two-delay calculation](https://github.com/eliottcassidy2000/math/blob/be5f2ebda05ed5f8b13187a7442b423452b07cb7/research/nemenyi-marked-period-tensor-two-independent-prime-power-delays.md) uses a unit reference period to give exact channels and marked precision maps. The simultaneous translation cutoff has an intrinsic simplification: **after rotation already closes, all unit material constants disappear from the obstruction, and the central second moment is origin-independent at exactly the required precision**. This is an algebraic model of the archived period equations, not a p-adic constitutive law.

Let R=Z_p and S=R[i] with the marked conjugation, including the split or ramified cases. Keep named vectors J,I,K in S^n and unit scalars λ,μ∈R. Suppose a marked reference component J₀ is a unit. Put
```
t=I₀/J₀,     E=I−tJ,       U=K−t² J,       W=conj(J).
```
Write r for the coefficient valuation of E and d₀ for the largest d with the real module class of U in S^n/RW divisible by p^d. This quotient is free: W has a unit real coordinate. The actual full cutoff is
```
d = min(r,d₀).
```

## Exact marked elimination at every precision

A rotating state has conj(b)=−a t and aE=0. Because a is real, also a conj(E)=0. The archived translation row
```
λ(aK+conj(b) I) + μ(conj(b) conj(I)+c conj(J))
```
therefore equals, **on rotating states**,
```
λ a U + μ(c−a t conj(t)) W .
```
Replace c by the marked coordinate c'=(μ/λ)(c−a t conj(t)). This is an integral triangular gauge with integral inverse. The residual equations are precisely aE=0 and aU+c'W=0, with no λ or μ. Hence after one unit coordinate of W is used to read c', the a-coordinate of a full state is exactly p^max(N−d,0)·(R/p^N) at precision N. There is one unrelated free pressure anchor. All displayed changes commute with reductions; no stable-size channel is being identified with an identity transition map. The raw excess s without first imposing rotation may depend on the material constants; the assertion concerns the simultaneous cutoff d.

If a different marked unit reference is used, t changes by a δ divisible by p^r. Then U changes by a multiple of p^r in S^n, so min(r,d₀) is unchanged. More strongly on the actual rotating states at every precision, aδ=a conj(δ)=0. Thus the chosen values a t and a t conj(t), and consequently the pressure-amplitude correction itself, are identical even though the chosen gauges on the entire unconditioned module differ.

## Coordinate-free ideals, and changing the physical origin

Compute r without a reference as the coefficient valuation of the minors J_i I_j−J_j I_i: the unit component J₀ lets one recover all E_j from those minors and conversely. In the real coordinates of S^n, d₀ is the valuation of the ideal of the 2×2 minors of the two-column matrix [W U]. Thus d is the valuation of the sum of these two ideals. The second ideal can depend on the reference before the sum; within the sum it is canonical.

Under an affine change z'=uz+w with u a unit of S, transform the squared isothermal derivative by h'=h/u². The formal period law obtained from h' dz'=h dz/u is
```
J'=J/u,  I'=I+(w/u)J,  K'=uK+2wI+(w²/u)J.
```
Then t'=ut+w, E'=E, and U'=uU+2wE. The real line R·conj(J') is the image of R·conj(J) under multiplication by u (the scale u conj(u) is a real unit). Therefore the quotient tests for U and U' agree modulo the rotation ideal. This proves invariance of the two simultaneous cutoffs r,d, not just of the final ranks. At p=2 an integral origin translation even changes U only by a vector divisible by p^(r+1) when r is finite. No division by 2 or by a ramified eigenvalue is involved.

For an exact contrast with a free-choice observer: take the two remaining real coordinates so E has a nonzero value of valuation r while U lies in RW. Then full descent has exactly the rotation delay r, for all unit material constants, even though the unconditioned translation row includes −μt conj(E). Conversely choose E=0 and a primitive class [U] with valuation s; the entire loss is the central second moment at depth s. This separates the two tests without spoiling the ordered transport.

## Archive routes

- [Real eleven-signature classification](https://github.com/eliottcassidy2000/math/blob/e669c43e18f55e50e88f7bf5230c13bd16deaf96/research/nemenyi-complete-descent-signatures-and-pentagon-ports.md) already sees K−t²J when I=tJ exactly. The finite-precision transfer is to keep it after rotation only annihilates E on the named state.
- [Airy force and turning moment](https://github.com/eliottcassidy2000/math/blob/adc7941c26b5324431f23dcdd3eda6e0b76031c6/research/ramanujan_nemenyi_pentagon_airy_force_torque_holonomy.md) treat separate loop observables; selecting the origin is not permission to discard the turning moment.
- [Named tournament matrix product](https://github.com/eliottcassidy2000/math/blob/adc7941c26b5324431f23dcdd3eda6e0b76031c6/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md) preserves the shared middle registration rather than its marginal lists. Here J,I,K must be assessed on the same named loops, and the minors are of the joined real vectors.
- [Marked pressure pentagon and Hurwitz transport](https://github.com/eliottcassidy2000/math/blob/9023bd46a188bbd2fcff25311589170f79705d70/research/nemenyi-pressure-pentagon-realizes-marked-hurwitz-return.md) separates rebracketing from endpoint return. The canonical ideals here are additional tests on a coherent family of loops, not consequences of the pentagon alone.
