# One isothermal stress, two golden transports, one pentagon of comparisons

This develops the [fixed-net Neményi stress circuit](../quintic_det_stress_sign_circuit_20261203/README.md), the [old pressure-only probe](../pollock_nemenyi_parabola_blind_pressure_20261208.md), and the [marked Mac Lane pentagon](../mac_lane_tournament_comparisons_20261208/README.md). It also uses the [integral golden return](../golden_quintic_ramified_transport_20261209/README.md), rather than identifying a geometric five-cycle with associativity. Historical context: [Neményi](https://doi.org/10.1002/zamm.19330130506), [Mac Lane](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf).

## Two literal sample transports from a single field

Use z=x+iy and the local isothermal chart Z(z)=(2/3) z^(3/2) away from 0. The branch change negates Z and leaves the two orthogonal coordinate foliations unchanged. Its squared derivative is h=z. Fix the stress
\[
 \lambda=c+dy,\quad q=z\lambda,\quad p=p_0+dxy .
\]
Here p is the mean normal stress and q is the marked deviator (sigma_xx−sigma_yy)/2−i sigma_xy. This is not merely a direction field: an actual biharmonic Airy function is
\[
 \chi=\frac{p_0}{2}(x^2+y^2)-\frac c6 x^3+\frac c2 xy^2+\frac d3 xy^3 .
\]
The stress components are chi_yy, chi_xx, −chi_xy in the usual order. In particular Delta chi=2p_0+2dxy is harmonic. Where lambda>0 the principal stress lines follow the prescribed net in the convention of the previous work. Choose c=2,d=1 for both of the following samples, or choose c>|d| so the normalization is harmless along the unit circle and y=1.

1. **Pressure along y=1.** At unit horizontal steps, p increases by d, while its normalized deviator amplitude stays c+d. The endpoint state at adjacent samples (p_(j+1),p_j) satisfies p_(j+2)=2p_(j+1)−p_j. Thus the step is literally the companion A(2)=[[2,−1],[1,0]], and five steps add 5d to both readings. It is a pressure increment within one fixed stress, not a deformation of the net, nor something the sign comparator can read.
2. **Deviator along the unit circle.** Read q/lambda=z at five equally spaced angles. With theta=2pi/5 and a_j=Re(q_j/lambda_j), we have a_(j+2)=alpha a_(j+1)−a_j, where alpha=2cos(theta)=phi−1. The pair (a_(j+1),a_j) is a faithful real two-coordinate reading of the rotating marked sample, since sin(theta) is nonzero. Its step is A(alpha) and its fifth return is identity. The multivalued primitive Z is not being used as a global single-valued function; the net and the stress are well defined across its sign transitions.

Thus the two normalized real branches of B_5 are physically sampled from one and the same Airy field. They are different observations and different sample paths. The arithmetic gluing is not asserted to be an elastic deformation between these paths.

## What Mac Lane's pentagon says here

Group the five prescribed steps into four consecutive blocks of lengths (1,1,1,2). Each block is a graph span of the transfer A^m on the marked adjacent-sample state. Its binary composition is the fiber product keeping the two named states at the interface. For four blocks every grouping is canonically the record (v_0,v_1,v_2,v_3,v_4) with v_i=A^(m_i)v_(i−1). The associators leave every one of these states unchanged. The two routes around Mac Lane's pentagon therefore agree on the full record, over every base ring including the nonreduced conductor. They both give the same five-step return; **they do not say that that return is distinctively identity.**

In the discrete Dirichlet formulation u_(j+1)=x u_j−u_(j−1), an interval of m steps can be eliminated from its two endpoint values using the unit C_m(x) when it is invertible; here C_m is the second-kind polynomial with C_m(2)=m. Near the mod-5 conductor every proper consecutive block has m≤4, so in B_5/5^k all intermediate eliminations in all five parenthesizations are regular. But on the complete interval C_5=f_5(x) is a nonunit. The final boundary-value compression is a *relation*, not an everywhere-defined graph of a Dirichlet-to-Neumann function. Keeping adjacent samples through the pentagon avoids this failure. The pressure slope is the simplest real example of the state that must stay marked.

There are three different fives: Neményi's local family of stress parameters, the five spatial steps in the angular sample, and the five bracketings of four transfers. The bridge is the explicit pressure/deviator transport and named shared states, not equality of those fives.


## Later exact extensions

- [Three actual pressure periods in one globally injective isothermal chart](https://github.com/eliottcassidy2000/math/blob/55323e9ec797480056f27359de1d94a88b983b16/research/nemenyi-three-hole-pressure-period-rank.md): global pressure reduces five local parameters to two, even though marked translations satisfy the pentagon.
- [One marked digit for the arithmetic associator gauge](https://github.com/eliottcassidy2000/math/blob/474861eeaf3ab5637752065c85d55827e2f149f6/research/nemenyi-mac-lane-conductor-refinement-gauge-depth.md): the full conductor clock trivializes the five coarse classes, with an exact pressure-precision cost for reading the correction.
