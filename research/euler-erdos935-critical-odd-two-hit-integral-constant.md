# Odd two-hit interiors have an exact surplus-dependent volume constant

The [even-interior critical law](https://github.com/eliottcassidy2000/math/blob/7b1623efcc97bddcf8237531a764007a50cbd227/research/erdos935-critical-even-two-hit-exact-constant.md) has a logarithmic factor, with every gap tending to zero under the conditioned law. For the odd interior the leading constant depends on the physical surplus Z. At critical spacing s=1/2, let k=2j+4, j≥0, so there are 2j+1 interior gaps and two boundary gaps. Put B=1/4. The Lebesgue near-optimal volume is asymptotic to

    (ε/B)^(j+2) / (j+2)! · I_j(Z),

where the explicit integral over j+1 surviving gaps is

    I_j(Z) = ∫_(a_i≥0, Σa_i≤Z) [(1+u_0)(1+u_j) ∏_(i=1)^j (u_(i−1)+u_i)]^(-1) da_0…da_j,
    u_i=1−e^(−a_i).

For j=0 the empty product gives the four-probe coefficient 8∫₀ᶻ(2−e^(−a))^(-2)da, with upper limit Z. The conditioned surviving-gap vector has density proportional to that integrand. The normalized boundary loads and even interior loads are independently uniform on the (j+2)-dimensional simplex of total load at most one. These are model-volume statements, not prime counts.

## Proof in the exact critical coordinates

Use the exact deficit from the even-interior theorem, B times the two boundary variables w=1−e^(−z) plus all adjacent products of w. Keep the odd interior surpluses a_0,…,a_j in their original coordinates, and write u_i=1−e^(−a_i). Scale each even interior coordinate by its two neighboring factors: if its w-value is v_i, set q_i=v_i(u_(i−1)+u_i)/(ε/B). The scaled left and right boundary loads are y_−=w_left(1+u_0)/(ε/B) and y_+=w_right(1+u_j)/(ε/B). Each adjacent product involves exactly one of the scaled coordinates, so their total constraint is exact: Σq_i+y_−+y_+≤1. The scaled Jacobian includes the two extra factors (1+u_0)^−1 and (1+u_j)^−1 from the boundary loads. These factors persist even when j=0: both boundary gaps then touch the same surviving interior gap.

For almost every surviving vector with total surplus <Z, the scaled coordinates' original values tend to zero and the surplus constraint tends to the stated simplex in a. Their Jacobian factors (1−w)^−1 are bounded by e^Z on the schedule domain. For integrability of ∏(u_(i−1)+u_i)^−1, choose strictly decreasing θ_i in (0,1), i=1,…,j. On the bounded surplus domain u_i is comparable to a_i. Weighted AM–GM bounds each reciprocal by a constant times a_(i−1)^(−θ_i) a_i^(−(1−θ_i)). At each interior a_i the combined exponent 1−θ_i+θ_(i+1) is strictly below one; the endpoints also have exponents below one. This is an integrable bound, so dominated convergence gives the product law and exact constant. The boundary correction distinguishes these odd interiors from the even logarithmic case, where all original gap coordinates tend to zero.
