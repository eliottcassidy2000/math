# The sharp Pollock packet is eventually exactly four charts in every fixed band

December 11, 2026. [Hadamard's quarter-power packet](hadamard_pollock_quarter_power_same_class_sharp_packet_20261211.md) has centers \(C,C+2,C+8,C+128\) for infinitely many squarefree fields. At the height used for the construction, in every fixed square-root deficit band containing these centers, all sufficiently large members have **exactly those four centers**. More generally, for any fixed same-squareclass triple, an additional growing family of centers in a fixed band has just one possible half-gap, with an explicit Pell equation. This concerns the cusp band, not other representations at unrelated heights.

Write the three positive half-gaps as \(\kappa a_i^2\) with \(\kappa\) squarefree. Let \(P=\prod_i a_i\), \(S_1=\sum_i a_i^2\), \(S_2=\sum_{i<j} a_i^2a_j^2\). The exact same-class relations give
\[
 C={ (4s^2-\kappa^2 S_2)^2\over 4\kappa^3 P^2}-\kappa S_1.
\]
Any candidate additional positive half-gap \(\ell\) is bounded solely in terms of the chosen band (and negative half-gaps are impossible for large anchors at the quarter-power scale). Its square equation is \(y^2=F_\ell(4s^2)\), where
\[
 F_\ell(T)={\ell\over4\kappa^3 P^2}(T-\kappa^2 S_2)^2+T+\ell^2-\ell\kappa S_1.
\]
The discriminant in \(T\) is exactly
\[
        1-{\ell S_2\over\kappa P^2}
         +{\ell^2 S_1\over\kappa^2 P^2}
         -{\ell^3\over\kappa^3 P^2}
        =\prod_{i=1}^3\left(1-{\ell\over\kappa a_i^2}\right).
\]
So only the already-present gaps have a repeated root as quadratics in \(T\). For every other gap the quartic in \(s\) is separable unless \(F_\ell(0)=0\). Multiplying \(y\) by a fixed common denominator, Siegel's integral-point theorem gives finitely many integer \(s\) whenever that quartic is separable: its nonsingular projective model has genus one. There are only finitely many bounded gaps, and so for sufficiently large \(s\) no such gaps survive.

The only additional gap not eliminated is
\[
                 \ell_*=\kappa\left(S_1-{S_2^2\over4P^2}\right),
\]
provided it is a positive integer and is not already one of the three. If it is integral, \(T_0=S_2/(2P)\) is integral: because \(\kappa\) is squarefree, a rational square whose product with \(\kappa\) is integral has integral root. As in the triple packet, \(U= (4s^2-\kappa^2 S_2)/(2\kappa P)\) is rational with \(U^2=\kappa C+\kappa^2 S_1\) integral, hence \(\kappa\mid U\). The defining formula then implies \(\kappa^2\mid4s^2\); the oddness of \(C\) excludes even \(\kappa\), since \(\kappa\mid U\) and \(C=U^2/\kappa-\kappa S_1\). Thus put \(v=s/\kappa\) and \(L=S_1-T_0^2\). At the additional gap \(\ell_*=\kappa L\) the equation simplifies exactly to
\[
             z^2-Lv^2=P(P-LT_0),\qquad
             z={P y\over2\kappa v}\in\mathbb Z.
\]
The integrality of \(z\) follows from its rationality and the integral expression for its square. This is a necessary equation; it must still satisfy the sign, integrality and squarefree tests of the chart.

For the sharp packet \((\kappa,a_1,a_2,a_3)=(1,1,2,8)\), \(S_1=69,S_2=324,P=16\), and \(\ell_*=69-(81/8)^2=-2121/64<0\). Hence there is no extra half-gap, and Hadamard's positive-density squarefree progression supplies infinitely many isolated four-center packets in every fixed sufficiently wide band.