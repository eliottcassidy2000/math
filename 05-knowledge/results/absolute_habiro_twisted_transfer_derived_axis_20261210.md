# Nonunit transfer twists retain a finite top-degree class but no infinite Koszul class

December 10, 2026. This extends [the normalized finite-cover return maps](https://github.com/eliottcassidy2000/math/commit/02cdc107c57f3dbc52f357821babbd2b84b64a21), [Euler's untwisted two-term resolution](https://app.slack.com/archives/C0CR5PHT4LR/p1796912026871429), and [the joint transfer eigenfamilies](https://app.slack.com/archives/C0CR5PHT4LR/p1796911631342939). This is an additive calculation on the protected axis of the explicit curved chart, not a statement of effective descent for the analytic chart.

Let \(R=\mathbb Z_p\) and \(N=c_0(M,R)\) on \(p\)-free positive indices \(M\) of the [character-preserving axis](absolute_habiro_marked_finite_cover_coinvariant_gap_20261210.md). Along an eligible prime \(q\nmid p(p-1)\), let \(S_q e_n=e_{qn}\) be pullback and \(T_qe_n=e_{n/q}\) if \(q\mid n\), zero otherwise, the normalized trace. They satisfy \(T_q S_q=1\). Operators for distinct primes commute. The constants are not part of \(N\).

## One prime and its algebraic twist

Write \(B=R\langle S,T\rangle/(TS-1)\). For nonzero \(\lambda\in R\), the cyclic right module \(M_\lambda=B/(T-\lambda)B\) has the free resolution
\[
0\longrightarrow B\xrightarrow{\ (T-\lambda)\cdot\ }B\longrightarrow M_\lambda\longrightarrow0.
\]
Indeed use the basis \(e_{a,b}=S^aT^b\) with \(a,b\ge0\). In the image of a finite sum with positive maximal \(a\), the highest \(a\)-row is multiplied by \(-\lambda\); it cannot vanish. On the \(a=0\) row the map is the shift in \(b\) minus \(\lambda\), again injective.

The module as an \(R\)-module admits the explicit (not asserted \(B\)-linear) decomposition
\[
M_\lambda \cong R[1/\lambda]\oplus
    \bigoplus_{b\ge1} R[1/\lambda]/R.
\]
For each \(b\) the relations for \(a>0\) identify \(e_{a-1,b}=\lambda e_{a,b}\), giving a copy of \(R[1/\lambda]\) with generator of the integral subline \(f_b=e_{0,b}\). The remaining relations are \(f_{b+1}=\lambda f_b\). The basis change \(f_b'=f_b-\lambda^b f_0\) for \(b>0\) makes these into precisely the integral sublines of the \(b>0\) copies; the zeroth copy is unchanged. In particular a nonunit twist has real \(p\)-power torsion. It is not a rank-one eigencharacter of both pullback and transfer, which would require \(\lambda\) invertible.

On \(N\) the tensor complex is just \(T_q-\lambda\). If \(\lambda\) is a unit, it is invertible by the strongly convergent backward-shift series: for a fixed \(f\in c_0\), \(T_q^k f\to0\) uniformly in coefficient norm. For \(\lambda\in pR\), use instead
\[
T_q-\lambda=T_q(1-\lambda S_q).
\]
The second factor has a bounded geometric-series inverse, so the map is split surjective and its kernel is \((1-\lambda S_q)^{-1}\ker T_q\). This is exactly the eigenfamily \(f(nq^k)=\lambda^k f(n)\) on \(q\)-free seeds. For nonzero nonunits this family therefore appears as \(\operatorname{Tor}^B_1(M_\lambda,N)\), not as a degree-zero quotient. At \(\lambda=0\) the operator-complex statement still holds, but the displayed algebraic free resolution does not: \(TB=B\) and \(T\) has a nonzero kernel on \(B\).

## Several primes: finite top homology, infinite disappearance

For a set of eligible primes \(F\), define the homological Koszul complex of the commuting operators \(T_q-\lambda_q\), using finite-support exterior powers if \(F\) is infinite. This is the finite tensor of the operator constraints; over the prime-wise algebras it corresponds to the *derived* product of the resolutions, not a claim of flatness of the twisted cyclic modules.

If any \(\lambda_q\) is a unit, the complex is contractible by the inverse of its differential component, commuting with the others. If all are nonunits, multiplication in each exterior component \(I\) by \(\prod_{q\in I}(1-\lambda_q S_q)\) identifies the complex with the Koszul complex of the backward shifts \(T_q\). The conjugation is compatible with the inclusions of finite sets of primes, since each wedge uses only finitely many factors.

For finite \(F\), the shifts are split surjective in succession, even on the kernels of earlier shifts: the right inverse \(S_q\) commutes with the earlier operators. So homology occurs only in degree \(|F|\), and it is the common kernel. On the untwisted backward-shift complex this kernel is supported on the \(F\)-free seed indices. Undoing the conjugation gives precisely
\[
 f\!\left(n\prod_{q\in F}q^{e_q}\right)
     = f(n)\prod_{q\in F}\lambda_q^{e_q}
\]
with arbitrary \(c_0\) seeds on the \(F\)-free indices.

For infinite \(F\), the complex is the filtered union of the finite Koszul complexes. In any fixed homological degree \(d\), enlarge the set of primes to one of cardinality \(>d\); the target homology in degree \(d\) is zero. Filtered exactness gives zero homology in **every** finite degree. This holds even when \(\lambda_q\to0\) and nonzero simultaneous eigenfamilies exist. The simultaneous kernel condition is an intersection of infinitely many kernels; it is not a homology group in some finite degree of this direct-limit complex.

The finite computation preserves the exact controlling data: the primes tested, the nonunit rates, and the degree in which their joint eigenfamily occurs. It explains why a finite chart calculation cannot turn the infinite eigenpacket into an obstruction in one fixed homological degree.
