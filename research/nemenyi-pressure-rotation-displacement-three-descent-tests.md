# Stress, rotation, and displacement have three distinct period tests

Extend the [Neményi pressure-scale pentagon](https://github.com/eliottcassidy2000/math/blob/d2e9a3d16322a92b20925a93ad63de4401e46233/research/nemenyi-mac-lane-global-pressure-monodromy.md) to include **single-valued elastic displacement**, when the chart multiplier is trivial and h is global. This is a linear plane constitutive model with no prescribed boundary tractions.

Write z=x+iy, q=σxx−σyy−2iσxy, p=σxx+σyy, and use real positive constants α,β with strain trace αp and conjugate deviator εxx−εyy−2iεxy=βq. This includes ordinary homogeneous isotropic plane stress for suitable constants. In the stress normal form,
```
q=h(a|z|²+bz+conj(b)conj(z)+c),
F'=h(az+conj(b)),       p=d−2 Re F.
```
For a loop γ put J=∮h dz, I=∮zh dz, K=∮z²h dz. Then the three tests, in order, are:

1. **Single-valued stress:** Re(aI+conj(b)J)=0 on every loop.
2. **Single-valued infinitesimal rotation:** aI+conj(b)J=0 as a complex number on every loop.
3. **Single-valued displacement:** after test 2 has passed, the complex translation vector
```
[(2α+β)/2] (aK+conj(b)I) + [β/2] (conj(b)conj(I)+c conj(J))
```
vanishes on every loop.

The last two are necessary and sufficient for a global displacement in this model (up to rigid motion).

## Derivation

For complex displacement U=u+iv and ω=(v_x−u_y)/2, the strain equations are
```
2∂zU=αp+2iω,       2∂bar U=β conj(q).
```
Equilibrium gives ∂z conj(q)=−∂bar p. Equality of mixed derivatives is therefore exactly ∂bar[(α+β)p+2iω]=0. With real constants absorbed into p and ω, this analytic combination is constant minus 2(α+β)F. Since α+β>0, pressure and rotation both descend exactly when the primitive's full complex periods vanish, proving test 2.

Now F exists globally. Up to a constant multiple of dz, the closed displacement differential is
```
dU=−[(2α+β)/2] F dz + [β/2] (conj(F) dz+conj(q)dconj(z)).
```
The second parenthesis is d(z conj(F)) + conj(h(bz+c)dz): expand conj(q) and use conj(F')=conj(h)(a conj(z)+b). Integrate the first term by parts using d(zF), and the second exact term drops out of all periods. This gives test 3. On a connected plane domain a closed complex one-form is the differential of a global complex function precisely when its periods vanish. This establishes sufficiency as well. Changing the normalization of F adds a constant multiple of dz, which never changes the test.

## The same annulus exhibits all three failures

Take h=1/z on 1<|z|<2. Then J=2πi and I=K=0 for its generator. Set a=0 and c>4 to keep the amplitude positive for the following choices.

- b=i: the pressure already fails to return (−4π).
- b=1: stress returns, but rotation does not; the doubled rotation changes by −4π(α+β).
- b=0: stress and rotation both return, but displacement has translation jump −πiβc. Locally U=βc/2 log conj(z) plus a linear/rigid term, so its period can also be checked directly.

Thus forcing the original five-parameter stress chart to close, or even keeping its pressure register, is not sufficient for global displacement. The associative composition law applies to the appropriately marked transport in each case; changing parentheses cannot remove any one of these periods. These are analytic topological obstructions, not models of prescribed loads or mixed-characteristic Frobenius.

## A missing dimension: the global-displacement stress space is never three-dimensional

Count compatible **stress parameters** admitting some global displacement, i.e. discard the independent rigid displacement choices. The additive stress trace d never enters the periods. For the remaining four real coordinates, exactly ranks 0,1,3,4 are possible, but **rank 2 is impossible**:

- If any loop has J≠0, its complex rotation condition independently determines the two real coordinates of b from a. Its translation condition then still has the independent nonzero c term β conj(J)c/2. Thus there are at least three independent real tests, leaving possible ranks 3 or 4.
- If all J vanish but some I≠0, that loop first forces a=0. Then its translation coefficient of conj(b) is ((2α+β)I+β conj(I))/2, nonzero because 2α+β>β. Thus b=0 as well; c never enters any loop in this case. The rank is exactly 3.
- If all J and I vanish, the only remaining test is aK=0 over the loops; this has rank one or zero.

All four possible dimensions 5,4,2,1 occur on the very same annulus 1<|z|<2, changing only the regular isothermal net. Respectively take h=1, h=z^(-3), h=z^(-2), and h=z^(-1)+(i/2)z^(-3). In the last case J=2πi, I=0 and K=−π, so rotation forces b=0 and translation then independently kills a and c, leaving just constant hydrostatic trace. The last h is nowhere zero on the annulus. This exclusion is for the trivial chart-multiplier branch and homogeneous isotropic positive α,β as in the note. Nontrivial chart multiplier already leaves only hydrostatic stress by the separate scaling argument.
