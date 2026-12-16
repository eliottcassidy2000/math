# The Neményi–Mac Lane pentagon with its missing global Airy period

Start with the repository's [fixed-net five-constant derivation](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/session285_five_web_20261112/stress/PROOF.md), [marked tournament associator](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/mac_lane_tournament_comparisons_20261208/README.md), and [pressure/deviator conductor pentagon](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md). The extension here is a global test on a multiply connected domain, not a claim that local plane elasticity or [Mac Lane coherence](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf) is new. For a related continuum result with its own hypotheses see [Sáenz, five constant theorem](https://link.springer.com/article/10.1007/s00707-008-0118-3).

## Four period coordinates are sufficient, and all four can matter

Let D be a connected planar domain and let h be a nonvanishing single-valued holomorphic function there. Locally use a square root of h to specify the isothermal net. On the universal cover the fixed-net elastic stress is described by
```
q=h(a z zbar+b z+bbar zbar+c),    dp/dz=−h(a z+bbar),
```
with a,c real, b=u+iv, and one independent real pressure constant. Use the full trace p and full deviator q as in the linked fixed-net derivation. Choose holomorphic F,G on the cover with
```
F''=−h(a z+bbar)/2,       G''=−h(b z+c)/2 .
```
Then the real Airy potential can be taken to be chi=Re(zbar F+G); its trace and deviator are 4 Re F' and −2(zbar F''+G''). Choose the real integration constant of F' to give the prescribed trace. Any two potentials for the same lifted stress differ by a globally affine function of x,y and hence have the same deck increments.

For a positive loop gamma, put A=integral F'' dz, B=integral z F'' dz, C=integral G'' dz, D0=integral z G'' dz. Double integration gives F→F+Az−B and G→G+Cz−D0. Thus the whole Airy period is
```
Delta chi = Re(A)|z|² + Re((C−conj(B))z) − Re(D0).
```
Global stress requires only Re A=0 for every loop (q is already single-valued, and the trace increment is 4 Re A). A global Airy potential requires the whole four-real-coordinate vector to vanish for every loop. This is about single-valued potentials, not a claim about boundary tractions or global displacements.

## A tetrahedral Pfaffian, not an arbitrary four-by-four obstruction

Write R_j=(2 pi i)^−1 integral z^j h dz = u_j+i v_j for j=0,1,2. Form the four outputs in the order [constant term, negative real part of the linear complex coefficient, negative imaginary part of that coefficient, radial coefficient], scaled by 1/pi. As a linear map on (a,u,v,c), they give the alternating matrix
```
  0    -v2    -u2   -v1
  v2    0    -2u1   -v0
  u2   2u1     0     u0
  v1    v0    -u0    0
```
and its Pfaffian is Im(R1²−R0 R2). The six off-diagonal entries are literally six signed tetrahedral edges. The three terms in the Pfaffian are the opposite-edge matchings, not the five bracketings. Rank is exactly 0 when all three R_j vanish, 4 when the Pfaffian is nonzero, and 2 otherwise: a real alternating form has even rank, and these six entries faithfully read the three complex moments. This gives an exact per-loop test that cannot have rank one or three.

On an annulus, where one loop generates periods, global Airy-admitting stress families can have dimensions 5,3,1 and no others. Examples:
* h=1: all five survive.
* h=z^−2: every stress is globally single-valued; Airy loses the two b directions to a purely affine period. No pressure-only test sees the loss.
* h=(i+z²)/z³ on 0<r<|z|<1/2: R0=1, R1=0, R2=i; Pfaffian −1. Only uniform pressure admits a global Airy potential. Yet a=c−1=b=0 gives the genuinely nondegenerate global stress q=h with constant trace and nonzero Airy period.

Across distinct holes rank can be 3: take h=z^−2+(z−1)^−3 on the plane with its poles and zeros removed. A loop about 0 kills (u,v) for Airy; a loop about 1 kills (a,v). Loops about zeros of h contribute no such moments. The joint kernel retains precisely c and the constant trace. Thus every possible global family dimension (1,2,3,5) occurs, and dimension 4 cannot occur because any nonzero individual loop has rank at least two.

## The literal associativity pentagon still closes

For one of the complex functions, a marked arc records d=end−start, I=integral F'' dz, K=integral (end−z)F'' dz. Transport on (F,F') adds d F' +K to F and adds I to F'. Consecutive records multiply by
```
(d,I,K)*(e,J,H) = (d+e,I+J,K+H+eI).
```
The mixed eI is the endpoint carry. For four arcs all five bracketings give the same state transport; keeping endpoints makes this the same graph-span associativity as the archived marked pentagon. The central K term is sum K_j + sum_(i<j) d_j I_i. Use identical transport for G. A loop can have d=0 with nonzero carry; no change of bracketing cancels it. The pentagon establishes faithful composition, while the skew period matrix tests whether the state actually descends.

Archive contrasts: [four-layer aliquot/log-zeta cancellation](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/aliquot_20q_balanced_log_zeta_20261209.md), [Habiro all-jet integral gauge](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/absolute_shtuka_completed_habiro_transport_20261209.md), and [AMM exact finite certificate and context](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/amm12592-snippet-context-confirmation-deathstar-coinC2.md).

## Measuring the hidden affine period by an actual cut load

Once the stress is single-valued, write the remaining loop increment as Delta chi=alpha x+beta y+gamma. For a positively oriented loop use the right-hand normal (dy,−dx); then the traction one-form is (d chi_y, −d chi_x). Its resultant is (beta,−alpha). The total torque about z=0 is
```
−integral(x d chi_x+y d chi_y)
=−Delta(x chi_x+y chi_y)+Delta chi=gamma.
```
Thus force and torque are exactly the three independent physical checks omitted by pressure alone, and three noncollinear paired Airy-potential probes determine them. Without assuming global stress first, the fourth radial column also matters: four probes determine the full deck increment iff the probe sites are not on a common circle or line (the zero set of a real affine-plus-radial polynomial).

For the single net h=i/z², take a=b=0 and c=1. Locally chi=−(1/2) arg z plus a hydrostatic term: indeed G''=−i/(2z²), G=(i/2)log z. This is a nondegenerate global stress with zero resultant and torque −pi. Even observing stress and its total force around the whole loop therefore does not certify a global Airy potential. Conversely the rank-four example h=(i+z²)/z³ realizes every real triple (Fx,Fy,torque) after imposing zero pressure period, by invertibility of the four-coordinate map. This statement does not prescribe any particular distributed boundary traction.
