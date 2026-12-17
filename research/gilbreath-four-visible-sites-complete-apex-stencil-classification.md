# The sharp four-visible apex stencil has one or two possible forms

The [all-width Lucas support theorem](https://github.com/eliottcassidy2000/math/blob/ffbf68affc6260cfb8bc971d3a575bd25d2b7c24/research/heraclitus_gilbreath_strict_apex_sharp_lucas_support_all_widths.md) determines the minimum number of visible sites. Here classify the *signed coefficients* at that minimum when the depth has exactly two binary ones. Write the depth N=a+b, with a=2^i<b=2^j. Any minimum-support stencil retains indices 0,a,b,a+b. Up to a common sign:
```
j≥i+2 : only (1,−1,−1,1);
j=i+1 : (1,−1,−1,1) and (1,−3,3,−1) are both possible.
```
So sparsest four-site support can be fixed while the magnitudes still distinguish a second-difference stencil from a third-difference stencil. Both choices are realizable in strict chambers at every indicated width, not just algebraically compatible.

## Classification

The residues mod two force all four named sites and exclude every other site at the minimum. The endpoint coefficients each have magnitude 1 because each endpoint has exactly one evaluation path. The stencil annihilates constants and affine sequences: the first comparison on the input is strictly positive, takes an affine sequence to a constant, and the next difference kills it. Thus its coefficient sum and index-weighted sum vanish.

Set the last coefficient t=±1. If the first is also t, then the interior coefficients u,v satisfy u+v=−2t and au+bv=−(a+b)t. This has the unique solution u=v=−t. If the endpoints have opposite signs, then v=−u and
```
u = t · (a+b)/(b−a).
```
Integrality requires 2^(j−i)−1 to divide 2^(j−i)+1. The odd divisor can then divide only 2, so j−i=1. The requested interior magnitudes are 3. This reasoning applies equally to the full eventual stencil of a non-strict input, provided it attains support four and is strictly increasing on row zero.

## Attainment

Write L_d=E^d−1. The first stencil is L_a L_b, realized by the [existing signed doubling construction](https://github.com/eliottcassidy2000/math/blob/ffbf68affc6260cfb8bc971d3a575bd25d2b7c24/research/heraclitus_gilbreath_strict_apex_sharp_lucas_support_all_widths.md). When b=2a, the second stencil is, up to sign, L_a³. Realize the first two copies as L_a² by starting with two ordinary (positive) forward differences, then adding their factors E^(2^j)+1 via the same signed doubling scheme. Append the third L_a with freely chosen signs after that prefix. There are exactly 3a=a+b stages, and no input sign is changed. Arbitrary planned signs after the first stage have a strict increasing realization by cumulative reconstruction from the positive apex. The [inverse-chain proof on dyadic-plus-one widths](https://github.com/eliottcassidy2000/math/blob/150177f3062f611fe4c5b4a8a36cb534b2e67355/research/gilbreath-dyadic-plus-one-apex-sharp-three-site-support.md) gives a separate realization of the L_a² prefix.

## Smallest profile-only distinction

For N=3 the two four-site examples are x=(0,1,3,4), with stencil (1,−1,−1,1), and x=(0,1,2,3), with stencil (−1,3,−3,1) chosen by its first nonzero moment. The second one has ties in its ordinary cone; choose a strict realization via the sign prescription if that is required. The first example already illustrates that a common support is not an equality of profiles. This extends the [four-site five-moment bound](https://github.com/eliottcassidy2000/math/blob/078adff83649952d1cb6e08bb5a3431b1c474e5e/research/gilbreath-four-site-apex-jet-degree-five-injective.md) to the sign options at widely separated indices, and complements the [Lucas window repair](https://github.com/eliottcassidy2000/math/blob/6c248ae50930df171249674aee05c3d1fdbdb859/research/gilbreath-polynomial-apex-lucas-window-tilings-and-faults.md), which needs only support. These statements do not assert prime occurrence.
