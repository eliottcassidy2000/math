# The golden pentagon, marked loops, and three exact tests of the 2–3 analogy

See [the survey and stopping rule](SURVEY.md), [the six-pass query ledger](repo-search-ledger.json), and [the preceding midpoint geometry](../log_kernel_midpoint_holonomy_20261206/README.md). The pair of numbers 2 and 3 often matters for different reasons. This note asks for a physical return law before transferring any conclusion.

## 1. One marked self-loop: how to recover a cancelled contact

After subdivision write a loop's midpoint relation with the endpoint held at x as
    D z=(B_1+B_2)x.
The halves may be distinct transports. The ordinary vertex-to-midpoint response is D^(-1)(B_1+B_2). If B_2=−B_1, it is exactly zero and no repetition of that one probe can recover the halves, even with arbitrary x. Now reverse the sign of one **marked** half. This is an orthogonal transport change with the same D, not an assertion that merely changing line length preserves D. With R_+,R_- the two complete response maps,
    B_1=D(R_++R_-)/2,        B_2=D(R_+−R_-)/2.
These equations work for vector channels and do not presume that B_1,B_2 commute. They distinguish which contact vanished. If one must keep the original orientation and can rotate one orthogonal half continuously in a planar channel, its response derivative is D^(-1)B_2 J for the quarter-turn generator J, which also separates the hidden term. This is the same measurement principle as the [shifted spanning-path probe](../spanning_switch_second_moment_geometry_20261205/README.md): change one shared mark, then read the joint effect. The latter is a proof about actual tournaments, while this equation is proof about their assigned metric-network readouts.

## 2. The golden quintic really is a return circuit, with a sharp inverse

For −f''+k² f=0 the transfer on (f,f') through length s is
    P(s)=[[cosh(ks), sinh(ks)/k], [k sinh(ks), cosh(ks)]].
It has determinant one and P(s)P(t)=P(s+t). On five equal lengths ell set x=2 cosh(k ell). Cayley–Hamilton gives tr P(ell)^5=D_5(x)=x^5−5x^3+5x. At total length L with kL=2 log(phi), the multipliers are phi²,phi^(−2), and the trace is exactly 3. In fact **any** subdivision with the same L has this return. The scalar quintic equation selects the uniform real segment length L/5, not the distribution of all five lengths.

There is a literal operator with **all five** golden roots, but it is not a real self-adjoint Green matrix. Let the shift R advance a five-site ring with boundary gain phi² so R^5=phi² I. The eigenvalues of R are z_j=phi^(2/5) zeta_5^j, and R+R^(-1) has eigenvalues z_j+z_j^(-1); its characteristic polynomial is D_5(X)−3, exactly the [old golden quintic](../golden_quintic_recursive_colors_20261203/QUINTIC.md). Four roots are nonreal since Im(z_j+z_j^(-1))=(phi^(2/5)−phi^(−2/5)) sin(2pi j/5). The circle with unitary boundary phase alone would give reciprocal multipliers on the unit circle instead. Do not mistake positive local Green energy for a self-adjoint realization of all five complex roots.

**Locate the seams, not just the circuit length.** Insert a small marked derivative jump I+epsilon N with N=E_21 at a point of the circuit. Its trace derivative is tr(P(L)N), independent of position by cyclicity. Thus even a perfect single marked trace probe cannot locate its seam. Put two independently marked jumps distance s apart along the circuit. The mixed derivative is
    tr(P(L−s) N P(s) N)
      = sinh(ks)sinh(k(L−s))/k²
      = [cosh(kL)−cosh(k(L−2s))]/(2k²).
The first equality follows from NPN=P_12 N. This reads the shorter separation min(s,L−s) exactly and is strictly increasing on [0,L/2]. It gives a practical inverse of all site positions: fix one anchor at zero and a second anchor at a distance strictly between zero and L/2. The distance to the first leaves two reflected possibilities; the distance to the second separates them unless the first already determined a fixed point. Therefore the mixed probes with two anchors recover every marked midpoint up to overall rotation and reflection. A directed orientation mark resolves the reflection. Unmarked return and one-mark return do not suffice; two independent marks create a genuinely relational observable.

There are two different meanings of a 2–3 return here. Dickson composition D_2∘D_3=D_6 holds for the continuous transfer. On the five golden labels multiplication by 2 followed by multiplication by 3 is the identity modulo five, but the propagation exponent has become k·6L, not kL. The old golden color calculation retains this distinction algebraically. Replacing the real length by its label quotient would make two very different circuits look identical.

## 3. An exact massive star–triangle obstruction

A scalar three-legged star made of length-l_i segments at fixed k>0 has a_i=k coth(k l_i), b_i=k csch(k l_i), so a_i²=b_i²+k². After eliminating the central site with A=sum a_i, the boundary matrix has diagonal a_i−b_i²/A and off-diagonal −b_i b_j/A (insert the product of the corresponding half-line signs for signed legs). To match each off-diagonal, a triangle with unmodified local physics must choose edge cross strengths b_ij=b_i b_j/A. Its diagonal at i is then the sum over j≠i of sqrt(k²+b_ij²).

**That diagonal is always strictly larger than the star's.** Indeed the star diagonal is sum_(j≠i) a_i a_j/A+k²/A. For each neighbor,
    sqrt(k²+b_i² b_j²/A²) > a_i a_j/A + k²/(2A);
squaring reduces this to A²−a_i²−a_j²−a_i a_j+3k²/4>0, true since A≥a_i+a_j. Summing proves the claim. Thus a pure massive star cannot be replaced by a pure massive triangle of matching physical edge lengths, even though all pair couplings can be made identical. An explicit negative vertex adjustment at each terminal restores the exact boundary matrix (and hence positivity of the resulting whole quadratic form). In the massless limit a_i=b_i and the adjustment vanishes: this is the familiar [electrical Y–Δ equivalence](https://www.sciencedirect.com/science/article/pii/S0024379598100873). A second obstruction stays present on the signed side: the off-diagonal signs created by a single star are s_i s_j, so their triangle product must be positive. No diagonal correction changes that sign.

This is a useful hostile for analogies to the [3D Pachner 2–3 move](https://arxiv.org/abs/2605.29443): matching the boundary topology does not ensure equality of a massive scalar action. Likewise the repo's [three-block tournament law](../../../01-canon/theorems/THM-5242-the-triangle-law-cyclic-joins-of-three-blocks-are-a-symmetric-trilinear-jacobi-form-diagonal-joins-read-the-metagraph-closure-mod-16-and-the-collatz-group-is-the-2-adic-norm-group-of-q-sqrt-minus-two.md) requires a full path-cover vector at each port, not scalar heights or just pair weights. A proposed 2-to-3 tournament rewrite should explicitly test the diagonal/self-response and signed return, then check its actual directed path count. Green equality by itself is not tournament equality.

## 4. Two further controls: commuting and noncommuting arithmetics

**Elliptic isogenies of degrees 2 and 3 really do commute at compatible marks.** Over characteristic different from 2,3, choose cyclic subgroups C2≤E[2], C3≤E[3]. They intersect trivially, so quotienting first by either one and then by the image of the other gives E/(C2+C3), canonically with its common quotient map. Rationality requires stable subgroup lines and is not automatic from a rational j-invariant. Geometrically there are 3 choices for a 2-line and 4 for a 3-line, and thus 12 marked order-six kernels. In a fixed isogeny degree there are ell+1 lines, and a named incoming dual removes precisely one direction, leaving two or three forward branches at degrees 2 or 3. Keep the marks and the square is an actual commuting transport; throw them away and an individual edge is no longer specified. Compare the [level-11 inverse fiber](../nemenyi_frobenius_inverse_fibers_20261206/README.md), where a geometrically available lift can have no rational representative.

**Collatz word maps show the opposite.** For relaxed odd steps F_a(t)=(3t+1)/2^a, F_a F_b and F_b F_a have the same linear multiplier but their values differ by 2^(−a)−2^(−b). This is an affine translation defect, not noise. Different orderings need not live on the same parity guard, so taking that difference is not an actual commutator move for one integer. See the prior [natural-boundary and commutator work](../procgen_continuous_20260925_natural_boundary_mahler_harmonic.md) and [Bell–Lagarias](https://arxiv.org/abs/1408.6884). Absolute target placement in Chan–Pak resembles this harder regime: the continuation data and the physical legality of the source both have to survive.

These results solve explicit inverse and replacement questions, not the open problems in the survey. Replay: node replay.js verifies the marked loop inversion, the golden trace and mixed seam formula, and the strict massive diagonal defect on representative triples.
