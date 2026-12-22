# Annealed-chart moving-bias coexistence at log(j)/M

2026-12-22 Hadamard. Extends Gauss's fractional moment transition at power 1/2, our [high-power chart constants](https://github.com/eliottcassidy2000/math/blob/8e401f9f17dd1b9f2d6c48643b726142aafc44c9/research/hadamard-erdos600-annealed-chart-power-moment-concentration.md), and Shannon/Littlewood's fixed-bias first moment. This is an additional moving-bias window, not the fixed-p exponential-rate transition. Restricted fiberwise #600 chart ensemble with critical fugacity theta.

Let M=2(2^j-1) independent physical flags, O=1-TV of full rooted forests. Define C_E=theta/[2 e^6(2theta+3)] for the favored split chart E=(1,0), C_0=e^-5(2theta+1)/[4(2theta+3)] for either equal-flag chart (overlap ~C_0/j). Fix a real power t>2. Let r_j=max(p_j,1-p_j) and h_j=log(r_j/(1-r_j)). Choose a definite majority sign; take

   M h_j = 2t log j + s + o(1),

s fixed real. Thus |p_j-1/2|~t log j/(2M), exponentially smaller than bias windows considered for fixed-chart dominance.

**Theorem.** In this window
  E O^t ~ 2^-M [C_E^t + e^(s/2) C_0^t].
The overlap-power tilted chart law converges to a two-point mixture supported on the split E chart and the constant majority chart:
  P_t(majority) -> e^(s/2) C_0^t/[C_E^t+e^(s/2)C_0^t].
Exactly at s=2t log(C_E/C_0) the two limiting probabilities are equal. Since C_E/C_0=2theta/[e(2theta+1)], this shift may be substantial on the s scale. If M h_j-2t log j tends to +infinity (respectively -infinity) the majority (respectively split E) dominates, provided h_j>=0; this dominance follows from the same uniform bound even outside the fixed-s window. The two equal-flag charts are no longer tied because the minority chart has an additional factor exp(-M h_j). The other split chart has vanishing overlap.

## Proof
The forest-compatible component argument (Riemann/Hardy) gives E O <= C_theta r_j^M uniformly in p_j, since every chart's probability <=r_j^M and the expected compatible chart count <=E 2^(R+S)=O_theta(1). Hardy/Shannon's sharp nonconstant fiberwise bound gives O<=C_theta/j² for every nonconstant chart (meaning not constant on at least one shore). Therefore
   E[O^t;nonconstant] <= C_theta,t r_j^M j^(-2(t-1)).
For t>2, this is o(r_j^M j^-t), uniformly, and the majority constant contribution itself is asymptotic to r_j^M(C_0/j)^t. Hence all nonconstant charts are negligible relative to the sum of the competing constants, irrespective of p_j. The four constant chart probabilities are exactly r_j^M, (1-r_j)^M and twice [r_j(1-r_j)]^(M/2)=r_j^M exp(-M h_j/2). Their overlap asymptotics are known (Shannon). In the stated scaling, E contribution relative to r_j^M j^-t tends to C_E^t exp(-s/2), majority contribution to C_0^t, others to zero. This yields posterior weights immediately. For the expectation in 2^-M form, log(2r_j)=h_j/2+O(h_j²) and M h_j²=o(1), so r_j^M=2^-M j^t exp(s/2)(1+o(1)). Combining proves the formula. In the regimes s_j->+/-infinity the ratio of the two leading contributions tends 0/infinity; the remaining constant opposite-majority is either exponentially suppressed or, near h=0, at most the majority term and hence negligible relative to E. Nonconstant remains o(majority) for t>2.

This demonstrates two different ordered phases separated by a finite logistic coexistence in a bias of order j/2^j. The t>2 restriction controls nonconstant contribution uniformly; reducing it to t>1 or analyzing t=1 in this near-fair window remains open. The fixed-p threshold t=1/2 on the leading exponential scale is separate.

Three old routes:
- [March TANH purity/odd-total chart](https://github.com/eliottcassidy2000/math/commit/87c9147fc8dbd4e6d70ca1796aa8c9d3ca9e8faa) motivates using log odds as the bias coordinate rather than raw p.
- [Apex midpoint inverse and odd-cycle phase coexistence](https://github.com/eliottcassidy2000/math/commit/980da3c3a3cc54ddfa65d893a0802f5c972b8746) distinguishes two coexisting structures from a smooth single optimum.
- [Adjacent-odd seesaw and rare cross-parity coexistence](https://github.com/eliottcassidy2000/math/commit/415daa643e06661fb4e0f9c19ece18052524747c) asks when rare competing structures share a boundary; here the exact offset is retained.
This is a rare selection effect in actual marked layer charts, not a numerical coincidence or a proof of an unrestricted conjecture.
