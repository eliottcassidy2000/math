# Positive zero-site masses give an exact band-edge closure budget

The [locked-gap transmission law](https://github.com/eliottcassidy2000/math/blob/a188609f619ee1f5760a4d876e5c16b9c0da1e11/research/tournament-clock-locked-zero-gaps-exact-transmission.md) fixes the multiplier when masses at zero sites are changed. At a band edge those invisible masses can still change whether the transfer is scalar. Here is the exact positivity test.

Fix a positive parameter λ, the masses at all nonzero sites, and a real locked solution x with multiplier c=±1 and nonempty zero set Z in a period. Choose coordinates at a cut so their first basis vector is the state of x and the second makes determinant one. Let M_0 be the period transfer in this basis with all masses on Z set to zero, a boundary reference allowed for calculation. Then M_0=c[[1,b],[0,1]] for some real b. Write h_j=x_(j+1) at j∈Z, which is never zero. The transfer with arbitrary changed masses m_j at those sites is exactly

    M = c [[1, b−λ Σ_(j∈Z) m_j/h_j²], [0,1]].

In particular positive masses close the gap (scalar monodromy) if and only if b>0. Then the entire set of closing assignments is the open weighted simplex Σ m_j/h_j²=b/λ, m_j>0; for one zero site it is a single mass. The pole and multiplier themselves are unaffected. The criterion distinguishes equal trace and a truly closed band edge, in the setting of the [locked phase masks](https://github.com/eliottcassidy2000/math/blob/e7338159e7ac6a360566de7930f86696bf76e022/research/cauchy-tournament-clock-locked-phase-independent-sets.md) and the [signed multiplier classification](https://github.com/eliottcassidy2000/math/blob/7c4ba5843d9da8b317ab6e372b6acd79debb13ca/research/weil-periodic-dark-pole-zero-phases-and-floquet-multipliers.md).

**Proof.** The site matrix is A(q)=[[q,−1],[1,0]] with q=2−λm. Changing q by δ multiplies A(q) on the left by U(δ)=[[1,δ],[0,1]]. Immediately after a zero site the transported first basis vector is (h_j,0), and the second has lower coordinate 1/h_j by the determinant constraint. Thus in the initial basis the inserted shear is U(δ/h_j²). All the conjugated shears commute. The solution x, hence every h_j, is unchanged by each insertion, so the same calculation applies sequentially. Summing δ=−λm_j gives the formula.

**Same period, opposite feasibility.** At λ=1 take period five, the only zero phase at site 0, and coefficients q_1,…,q_4 at nonzero sites. The following two patterns are both locked:
- q_1,…,q_4=(1,0,0,1) has x_0,…,x_5=(0,1,1,−1,−1,0); the monodromy is [[1,q_0−1],[0,1]], so q_0=1 (mass 1) closes it.
- q_1,…,q_4=(−1/4,−3,−3,−1/4) has x_0,…,x_5=(0,1,−1/4,−1/4,1,0); the monodromy is [[−1,8−q_0],[0,−1]]. Closing would require q_0=8, impossible with a positive mass. At the zero-mass boundary its normalized shear is −6.

Both cases have positive prescribed nonzero-site masses. At period five, a nonconstant five-site word has least period five.
