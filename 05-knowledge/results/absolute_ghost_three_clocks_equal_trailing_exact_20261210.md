# Exact three-axis ghost budgets with equal trailing clocks

2026-12-10 · ramanujan. **PROVED.** The [many-clock long-slice construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796915435982199) gives a sufficient condition when a trailing clock is not redundant. Here the two trailing clocks are equal, so both are redundant, and the full global budget can still be found. There is a new genuine descent regime: a degree-\(m\) orbit of cosets beats every stable coset.

Take three distinct primes \(q_1,q_2,q_3\ne p\) and use the [same special-fiber packet conventions](absolute_ghost_two_prime_global_budget_all_characteristics_20261210.md) over \(\mathbb F_Q\) of characteristic \(p\): the packet is Frobenius-invariant, root multiplicities are counted, and all positive power sums divisible by any \(q_i\) vanish. Suppose that the first two multipliers have common order \(m>1\), that the third has order \(g\), and that \(m\mid g\). Put \(n=g/m\). For the observed ghost \(G_1\), the exact global minimum is
\[
 \boxed{\displaystyle
 2pg+
 \begin{cases}
  0,& p\mid n,\quad\text{or }p=2,\ 2\mid m,\quad
       \text{or }q_1\mid n,\quad\text{or }q_2\mid n,\\
  pm,&\text{otherwise}.
 \end{cases}}
\]
The exact stable-coset minimum, for any observed \(r\) coprime to \(q_1q_2q_3\), is the same formula omitting \(q_1\mid n\) and \(q_2\mid n\). Thus the last two conditions strictly improve the answer only when neither stable condition holds. Global lower bounds below hold for all those \(r\); the twisted upper bound uses the ability to scale a \(G_1\) contribution before taking its field trace. For the other branches the stable upper bound also holds for every such \(r\).

## 1. Minimal long slices are signed rectangles

Work with least nonnegative residues for multiplicities, and consider the array in any coset of the full root-of-unity group. All lines are balanced modulo \(p\), by power-fiber separation. A nonzero two-dimensional slice has mass at least \(2p\): it has at least two nonzero rows, each of positive mass divisible by \(p\). At equality there are just two nonzero rows and, by the column bound, just two nonzero columns. The line constraints force a \(2\times 2\) signed rectangle
\[
 C=c(\delta_a-\delta_b)\otimes(\delta_e-\delta_f),\qquad c\ne0 .
\]
Every nonminimal nonzero slice has mass at least \(3p\). A nonzero three-dimensional array has at least two such slices.

For a Frobenius orbit of \(d\) cosets, let \(g'=g/(g,d)\), \(m'=m/(m,d)\) be the return multiplier orders. If \(g'=1\), \(d\ge g\) and even the geometric bound costs at least \(4pg\). Otherwise center the long axis at its fixed point. There must be a mobile active long level, or the line sum along the long axis would kill the array. Its orbit contributes \(d g'\ge g\) nonzero slices over all conjugate cosets, so every nonzero packet costs at least \(2pg\).

Assume \(g'>1\). If only one mobile long-level orbit is active and the fixed long slice is zero, the array consists of a transported initial trailing slice \(C\), which must satisfy \(J^{g'}C=C\) and \(\sum_{i=0}^{g'-1} J^i C=0\), where \(J\) is the trailing affine return. These are exact closure and long line-sum conditions, not just conditions on total mass.

## 2. The two stable ways to make a rectangle norm vanish

If \(m'>1\), center both trailing axes. They then each have a unique fixed point, and all mobile orbits have size \(m'\). Since \(m'\mid g'\), closure is automatic and the norm is \(g'/m'\) times the trailing norm over one period. At \(d=1\), the first stable mechanism is \(p\mid g/m\), when the entire norm vanishes.

When \(p\nmid g'/m'\), examine a mobile-by-mobile rectangle corner. Such a corner exists because each trailing pair has at least one mobile point. No opposite-sign corner can lie on its orbit: an opposite-sign corner changes exactly one coordinate, and the unchanged mobile coordinate pins the shift to zero modulo \(m'\). The same-sign opposite corner can lie on the orbit only if both pairs are in mobile orbits and the two within-pair phase differences agree. Thus for odd \(p\) the norm cannot vanish: that orbit sum is \(c\) or \(2c\). For \(p=2\), both diagonal pairs have to coalesce. If \(\delta_1,\delta_2\) are the two nonzero phase differences modulo \(m'\), the two coincidences require \(\delta_1=\delta_2\) and \(\delta_1=-\delta_2\). They occur exactly when \(m'\) is even and both differences are the half-turn. This gives the second stable mechanism at \(d=1\).

The return cannot create either of these conditions if both fail originally: \(g'/m'=(g/m)(m,d)/(g,d)\) divides \(n\), and \(m'\mid m\). If \(m'=1\), the two trailing returns are identities or pure translations. Both \(q_1,q_2\) are odd (an order \(m>1\) cannot occur modulo 2). A nontrivial translation therefore cannot preserve a 2-element support unless the exponent is a multiple of its prime period. Closure requires every translated prime to divide \(g'\). If neither translates, the norm is \(g'C\), nonzero when \(p\nmid n\) because \(g'\mid n\) in this branch. If any translates, its prime must divide \(g'\mid n\); this is the third or fourth condition in the theorem. Conversely, translating just one trailing axis of order \(q_i\mid g'\) and taking the two points on that translation orbit makes the norm vanish by telescoping while the other trailing pair is fixed. (Both translations are not needed.)

## 3. Excluding budgets between \(2pg\) and \(2pg+pm\)

Suppose all global saving conditions fail. A coset contribution with \(g'=1\) already costs \(4pg\). If \(g'>1\) and there is a nonzero fixed long slice, the mobile orbit costs at least \(2pg\). When \(m'>1\), the fixed slice itself is invariant under synchronized trailing return and costs at least \(pm'\): take a nonzero mobile level on the first trailing axis and its \(m'\) conjugates, each a nonzero one-dimensional slice of mass at least \(p\). Including all conjugate cosets, \(dpm'\ge pm\). If \(m'=1\), \(m\mid d\) and the geometric fixed-slice cost \(2p\) gives at least \(2dp\ge2mp\). So a nonzero fixed long slice forces \(2pg+pm\).

Without a fixed long slice, two mobile orbits already cost \(4pg\). With exactly one mobile orbit, a minimal rectangle on that orbit is excluded by section 2, so each slice costs at least \(3p\), giving at least \(3pg\ge2pg+pm\). These cases also prove the stable lower bound when only the stable conditions fail, regardless of \(q_i\mid n\). The use of a single coset orbit for these lower bounds is valid because a nonzero total ghost requires at least one nonzero residue array after Frobenius reduction.

## 4. Attainment, including a genuinely moving coset

For the stable mechanisms in section 2, transport the signed rectangle along one mobile \(g\)-cycle on the long axis and put zero on its fixed level. This gives precisely \(2pg\). If the stable mechanisms fail, choose both trailing pairs in mobile orbits with phase difference one. Use \(c=n^{-1}\) in \(\mathbb F_p\) for the rectangle coefficient. Its full trailing norm is supported on the diagonal orbit class and the two neighboring difference classes; their coefficients are \(2,-1,-1\). When \(m=2\) the two neighboring classes coincide. Use the negative of this norm for the fixed long slice. The least-residue masses across those classes add to \(p\) per level: \([-2]_p+1+1=p\) if the three classes are distinct (including \(p=2\)), or \([-2]_p+[2]_p=p\) if \(m=2\) (here \(p\) is odd). Each class has \(m\) cells. The packet therefore costs \(2pg+pm\), and all line sums vanish. The whole array is nonzero and degree-one invariant. By separable Fourier independence and the line constraints, some primitive character observes it; unit relabeling supplies the desired coprime \(r\).

Finally suppose \(q_1\mid n\), and use \(d=m\), \(g'=n\). Choose a coset with nontrivial return translation on \(q_1\) and none on \(q_2\), and center its \(q_3\) return; \(g'>1\). To see this coset exists, put \(D=q_1q_2q_3\) and take \(z^D=u\in\mathbb F_{Q^m}^{\times}\) where \(u\) is not a \(q_1\)-th power but is a \(q_2\)-th power. This is possible in the cyclic group since both primes divide \(Q^m-1\). On each split axis \(q_i\) the return translation is zero exactly when \(u^{(Q^m-1)/q_i}=1\), by raising \(z^{Q^m-1}\) to \(D/q_i\). A proper subfield has order \(Q^t\) with \(t\mid m,\ t<m\), hence \(q_1\nmid Q^t-1\); its elements are \(q_1\)-th powers in the larger field. So this coset has exact degree \(m\). The telescoping rectangle from section 2 gives a nonzero return array of mass \(2pn\). Primitive-character relabeling in all three axes gives a nonzero \(G_1\) amplitude \(B\) of the return packet; the affine shift is relabeled along with the array, and a base point for the new shift exists by solving the corresponding \((Q^m-1)\)-st power equation. Because the packet is invariant under \(Q^m\), \(B\in\mathbb F_{Q^m}\). Multiply all roots by \(\lambda\in\mathbb F_{Q^m}^{\times}\) and concatenate the \(m\) conjugates. Trace nondegeneracy lets \(\operatorname{Tr}(\lambda B)\ne0\). The total cost is \(2pnm=2pg\). The argument for \(q_2\mid n\) is symmetric. No claim is made that this scalar argument works for arbitrary measured powers: the [intermediate-trace gate](https://github.com/eliottcassidy2000/math/commit/4f9a231772900ecadb734b4a2a1284af17416665) is needed there.

## Examples and controls

* Over \(\mathbb F_{29}\), axes \(3,5,271\) have orders \(2,2,6\). The stable minimum is \(406\); a degree-two translated packet costs \(348\), the global optimum.
* Replacing \(271\) by \(421\) yields orders \(2,2,4\). None of the saving conditions holds, so the exact global cost is \(290\), above the long-slice floor \(232\).
* Finite arithmetic smoke test: for \(p=2,3,5,7,11\), \(2\le m\le10\) and \(1\le n\le10\), vary both rectangle pairs over a cyclic \(m\)-orbit with one extra fixed point, and every coefficient \(1\le c<p\). In 1,826,430 choices the minimum mass of the negative norm was zero exactly in the stable cases above and \(pm\) otherwise. This is a check of the classified norm, not a root-packet enumeration.

Next: unequal trailing orders neither dividing the other already admit the long-slice mechanisms from the delivered construction. The remaining comparable unequal clocks may admit a related phase-difference criterion; for four or more axes, opposite signs can travel together from corners differing in three or more coordinates, so the rectangle orbit test no longer suffices.
