# Raw versus observed Frobenius parity: a dyadic lift twist

[Shannon's composite hitting-set parity law](https://github.com/eliottcassidy2000/math/commit/fd0dcc2db530527b33f8ff349dd18b472de40144) treats a coprime observed character at the geometric minimum. The [two-axis composite calculation](https://github.com/eliottcassidy2000/math/commit/5c1ea04d8d013e0dd0d206ceb15b6e1860bfc48c) also handles noncoprime characters. In higher dimension, the difference matters: at an odd axis raw averaging still gives the expected sign, but at a dyadic axis Frobenius can move in the kernel of the observed power. The following gives both an exact positive extension and a sharp counterexample to indiscriminate substitution of critical prime powers into the sign law.

Let \(p\) be the characteristic, \(Q\) its field size, \(B\) the nonempty missing indices, and \(D\) the lcm of their \(p\)-free parts. Let \(r\) be the observed index, and \(\tau\ge2\) the hitting number of \(S_b=\{q\ne p:v_q(b)>v_q(r)\}\). Critical levels are \(L_q=q^{v_q(r)+1}\). Assume all effective axes \(q\) with \(v_q(D)>v_q(r)\) are odd. Then an unordered rational witness at the geometric minimum \(M_0=p2^{\tau-1}\) exists if and only if some minimum hitting set admits \(Q\equiv \epsilon_q\bmod L_q\) with \(\epsilon_q=\pm1\), and with even swap parity when \(p\) is odd. More generally a witness at this budget always supplies a minimum hitting set with sign conditions on its odd axes; the argument does **not** force the critical sign on a dyadic axis.

## The odd-axis extension

At minimum, all nonzero roots are in one Frobenius-stable coset of \(\mu_D\), by the coset decomposition and sharp geometric bound. Push its multiplicity vector through the \(r\)-power on the ratio labels. Its observed array is nonzero and all marginals on fewer than \(\tau\) axes are zero modulo \(p\), as in [the hitting-set proof](https://github.com/eliottcassidy2000/math/commit/ed872c637b78742321dcb0589cc25c5680458e74). Some marginal on exactly \(\tau\) axes is nonzero: if all vanished, the same mass bound at \(\tau+1\) would require \(2M_0\) roots. Its set of axes is a hitting set, since the marginal on any set missing one of the missing supports vanishes.

In this marginal, each nonzero slice on any chosen axis costs at least \(M_0/2\) by the mass bound at \(\tau-1\), and at least two slices are nonzero. Hence each axis has exactly two support values. Because the budget is tight, projection to this marginal cannot leave any actual integer mass unaccounted for in the least residues of its cells. The zero line sums force all cube cells to be nonzero and alternate \(A,p-A\); in particular each level of any chosen axis has exactly \(M_0/2=p2^{\tau-2}\) actual roots. Frobenius acts on the marginal by coordinate switches, with even total parity in odd characteristic.

For any odd \(q\) on these axes, average the raw labels separately over those two groups before taking the \(r\)-power. The group size is coprime to \(q\), and its mean retains the observed coordinate. The affine transformation of the raw labels therefore preserves or swaps the two means according to the observed switch. Their difference has order divisible by \(L_q\) in the raw \(q\)-group, proving the signed congruence. Conversely when critical signs are available, use the usual alternating product cube with coordinate levels \(1,\zeta_q\) of order \(L_q\). A common scalar \(z\) with \(z^{Q-1}=\prod_{\epsilon_q=-1}\zeta_q\) realizes all swaps. Every missing power identifies a hitting direction, and the measured ghost is \(z^r\prod(1-\zeta_q^r)\ne0\).

## A twisted rational packet at the minimum, with no dyadic sign

Take \(Q=p=29\), \(B=\{8,6,10\}\) and \(r=4\). The missing supports are exactly \(\{2\},\{3\},\{5\}\). Hence \(\tau=3\) and the first geometric budget is \(4p=116\). The unique minimum hitting set has critical levels \(8,3,5\), but \(29\equiv5\bmod 8\) is **neither** sign. Nonetheless there is a rational witness at exactly 116 roots.

Choose primitive roots \(u,v,w\) of orders \(8,3,5\) respectively. For \(i,j,k\in\{0,1\}\) set
\[
\alpha_{ijk}=z\,u^{i(1+4j)}v^j w^k,\qquad z^{28}=vw.
\]
Give even-parity addresses multiplicity 1 and odd-parity addresses multiplicity 28. Frobenius sends \((i,j,k)\mapsto(i,1-j,1-k)\), since \(29\equiv5\bmod8\) and \(-1\bmod3,5\). This preserves the multiplicities, so the unordered multiset is rational.

On taking eighth powers, the pair differing in \(i\) coalesces. On taking sixth powers, the pair differing in \(j\) coalesces: its ratio is \(u^{4i}v\), whose sixth power is 1. On taking tenth powers, the pair differing in \(k\) coalesces. Each coalesced pair has total mass 29, which gives every required missing power sum. Finally the fourth power removes the \(4j\) term in the raw eighth-root phase, so
\[
G_4=z^4(1-u^4)(1-v^4)(1-w^4)\ne0.
\]
The raw eighth-root phase changes from \(u\) to \(u^5\), but the observed dyadic coordinate remains fixed. The other switches pay for that lift, and the two composite missing powers forget it. Thus the critical dyadic congruence is not necessary in higher hitting dimension without a coprimality hypothesis, even when the hitting pair analogue is sharp in dimension two.
