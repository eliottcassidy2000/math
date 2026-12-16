# The isothermal pentagon needs two pressure marks, and three sites suffice

The [earlier conductor pentagon](https://github.com/eliottcassidy2000/math/blob/0f12a42472eff38b0d63bc27ba072ad4a24b2863/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md) composes adjacent sample states for two observations of one stress. Here the state is the entire five-parameter fixed-net stress, not the pressure-only recurrence or the rotating normalized deviator. The five charts have a sharp, rotation-uniform backup margin. The best unrestricted three-site chart is not equilateral, and is slightly stronger than a chart confined to a regular pentagon.

## The exact chart and its bad locus

On the same isothermal net h=(Z')²=z, take the local homogeneous, isotropic, body-force-free fixed-net family
`q=z λ,   λ=c+bx+dy+e|z|²,   p=p₀−Re((b+id)z²/2 + (2e/3)z³).`
In these conventions q_barz=−p_z and Δp=0, so the resulting symmetric stress satisfies local equilibrium and the biharmonic Airy compatibility. The chart Z=(2/3)z^(3/2) is locally defined off zero; its sign changes preserve the net. Measurements are signed λ and mean pressure p, not sign-only tournament edges. This uses the repository's [fixed-net stress model](https://github.com/eliottcassidy2000/math/blob/0f12a42472eff38b0d63bc27ba072ad4a24b2863/05-knowledge/results/quintic_det_stress_sign_circuit_20261203/README.md), not a boundary-traction theorem.

On the unit circle use unknowns a=c+e,b,d,p₀,E=2e/3. Three λ samples at distinct sites recover a,b,d from the three rows (1,cos θ,sin θ). Subtract their known second-harmonic contribution from two pressure samples at angles u and v. The residuals are p₀−E cos 3u and p₀−E cos 3v. Thus the exact determinant magnitude (in these normalized variables) is
`|det[(1,cos θ,sin θ)]| · |cos 3u−cos 3v|.`
These five real scalar marks are dimensionally minimal. Any choice with at most one pressure leaves a line in (p₀,E) unseen. The calculation does not exclude two amplitudes and three pressures at suitable placements; those are a different design. Our optimum below is for three amplitude marks and two pressure marks on three shared sites.

For equilateral three-site sampling all cos 3θ are identical, so even recording pressure at all three sites leaves one parameter invisible. On every regular pentagon, no real value of cos 3θ occurs at more than two vertices: multiplication of the five angles by three gives five distinct points on the circle. Therefore **any three** amplitude sites on a pentagon permit a two-pressure choice among those same three sites.

## Five cyclic charts close and tolerate one omitted chart

Use vertices θ_j=θ₀+2πj/5, with pressure pair j,j+1 and the extra amplitude at j+3 (mod 5). The extra site lies directly opposite the pressure midpoint. Put t=π/5, c_*=cos t, and D₀=4(1−c_*)(1+c_*)²(4c_*²−1). The five determinant magnitudes are D₀ times |sin(3θ₀+3t+6πj/5)|. The phases modulo π run through an equally spaced five-point grid. At most one chart is singular, and the sharp uniform bounds over θ₀ are
`largest determinant ≥ D₀ cos(π/10),   second largest ≥ D₀ cos(π/5).`
To see sharpness, measure the distance to the maximum of |sin| in a circle of length π. Halfway between neighboring grid points, the nearest distance is π/10. When a grid point hits the maximum, the second-nearest distance is π/5. These bounds are exact for this bank, and the second is what survives the worst deletion of a whole chart, not a coefficient error.

Let M_j denote the full five-reading chart. On the full-rank atlas the transition is M_k M_j⁻¹; it keeps the actual pressure and amplitude coefficient state, even when the strongest chart changes. Consequently any four composable comparisons, with the same named full-rank intermediates, have the same value in all five bracketings, which realizes the [Mac Lane pentagon](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf) on these recorded states. The determinant bounds are separate from this associativity: neither the abstract pentagon nor equality of pressure-only projections prevents a singular chart. A singular chart cannot be inverted or used as a replacement for a lost state.

## Sharp three-site placement in this mark pattern

Write the pressure endpoints as α±t with 0≤t≤π/2, and the third amplitude angle as α+s. Rotation of the columns in the amplitude matrix gives its determinant 2 sin t |cos s−cos t|. The pressure factor is 2|sin 3α sin 3t|. For fixed t the optimum takes s=π and |sin 3α|=1. With C=cos t the optimum determinant is therefore
`D(C)=4(1−C)(1+C)² |4C²−1|.`
The unique maximizing C on [0,1] is the root of 20C³−4C²−11C+1=0 in (0.0893,0.0894), with t about 84.876 degrees and normalized determinant about 4.1845761. For exact comparison, the derivative off C=1/2 has zeros given by this cubic and the irrelevant C=−1 factor. The other positive critical point is in (0.8056,0.8057). The cubic has at most two positive roots by its coefficient signs, and substitution checks the stated brackets. The latter bracket gives D/4 < 1.013 by bounding the three factors separately, while C=9/100 gives D/4 > 1.046. Check C=0,1/2,1 directly. This also proves global optimality without a numerical optimizer. In raw coordinates c,b,d,p₀,e the determinant is 2/3 times the reported value.

For a regular pentagon the pressure-pair half-separation is π/5 or 2π/5. The short pair attains D₀ with its opposite third site. Even allowing an arbitrary third site, the long pair's upper bound D(cos(2π/5)) is smaller (substitute cos π/5=(1+sqrt(5))/4 and cos(2π/5)=(sqrt(5)−1)/4). Hence D₀ is the best possible regular-pentagon determinant with this mark pattern and free orientation. The comparison concerns a determinant at calibrated sensors, not a condition number, a change in Airy compatibility, or arithmetic Frobenius descent.
