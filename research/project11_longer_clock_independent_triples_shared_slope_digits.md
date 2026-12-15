# Shared slope digits for two independent triples on a longer clock

There are three different tests. In the [original clock](https://github.com/eliottcassidy2000/math/blob/f410e4002310ce39fbab468387f3bfa1ba7a717d/research/project11_two_linked_triples_exact_multi_cut_budget.md), distinct linked triples cannot share a line even with independent seeds. In the [connected degree-60 quartet](https://github.com/eliottcassidy2000/math/blob/78698be66b50a5218cb9607e5479e5b0e564583b/research/project11-degree60-mandatory-slope-digit-is-artin-schreier.md), extending the clock repairs the incidence but forces a non-eigen slope digit. **For two independent seeds on the longer clock, sharing a line is always possible, but freezing its eigen-slope is a separate carry test.** For \(p\ge7\), the projected slope family is an affine coset determined by the two triples and their integer addresses. This result is for the first extra Witt digit.

## Exact projected image

Write \(K\) for the old degree-\(p\) clock field with \(S(y)=y+1\); write \(K'\) for the degree-\(p^2\) clock field, with \(S\) now actual Frobenius. Keep the old integer phase exponents \(n_t\), with \(n_t\equiv t\bmod p\). At a triple \(I\), let \(c_t=1/\prod_{u\in I\setminus\{t\}}(t-u)\) and define
\[
 D_I=\sum_{t\in I}c_t S^{-n_t} .
\]
As in the original-clock proof, divide out the first eigenvector and, when there is an extra prime-to-\(p\) ambient degree, project to \(K'\) by normalized relative trace. Dividing out the unknown seed gives a slope/intercept equation
\[
 yD_I L+D_I M=-(D_I/\delta)P+\gamma_I ,
 \qquad \delta=S-1.
\]
For clarity, the scalar here is \(\gamma_I=\sum_{t\in I}c_t(h_t-c_t^*)\), where \(c_t^*=([1+t]-(1+t))/p\bmod p\) and \(h_t=(n_t-t)/p\bmod p\), with \(0\le t<p\). This follows from \(\delta^{p-1}P=-1\). The constant \(\gamma_I\) may change with the actual integer phase exponent: if \(n_t=t+ph_t\), replacing \(S^{-t}\) by \(S^{-n_t}\) only changes \((1-S^{-t})P/\delta\) by the term involving \(\delta^{p-1}P\), a scalar. This is why upper phase digits must not be discarded for the forcing, even though they do not change the low symbols of the operators below.

For two triples \(I,J\), eliminate \(M\). The transported \(P\)-terms commute and cancel; the scalar carries are killed. The remaining operator on \(L\) is \(F=[D_J,y]D_I-[D_I,y]D_J\). The operator \(S^r\) shifts \(y\) by \(r\bmod p\), so the same commutator rule applies in \(K'\) even though \(S\) is no longer translation on every element of \(K'\). Let \(m\) be the first different \(\delta\)-coefficient of \(D_I,D_J\). It is the same \(m\in\{3,4,5\}\) as on the old clock, because upper phase digits enter the expansion only at order \(p\). The eliminated \(F\) starts at order \(m+1\), with nonzero coefficient, so \(FL=0\) is precisely \(L\in\ker\delta^{m+1}\). Inside \(K'\) this is still the subspace of \(K\) of polynomials in \(y\) of degree at most \(m\). Indeed \(K'\) has one Frobenius difference block and the old length-\(p\) block is \(\ker\delta^p\).

To test sufficiency, the forcing for \(D_I M\) now lies in \(K\), and \(K\subset\mathrm{im}\,\delta^2\) in \(K'\). The cross-multiplied equation alone can lose a constant carry. Put
\[
 U=M+\delta^{-1}P
\]
where \(\delta^{-1}P\) denotes any residue primitive in \(K'\). Then each equation is
\[
 D_IU=\gamma_I-yD_I L;
\]
here the formal quotient applied to \(P\) agrees with \(D_I\) applied to the chosen primitive because \(D_I\) has a factor \(\delta\). Above we only know the two right sides satisfy the cross-multiplied equation. **There is one more condition:** divide each \(D_I\) by \(\delta^2\) before comparing the right sides. If \(D_I=\delta^2 d_I\), the necessary and sufficient condition is
\[
 d_J(\gamma_I-yD_I L)-d_I(\gamma_J-yD_J L)=0 .
\]
Both \(d_I\) have constant coefficient \(1/2\). The constant carries therefore survive this tighter comparison. The commutator on the left has leading degree \(m-1\), with the same nonzero coefficient as \(F/\delta^2\) acting on old \(L\); this follows by applying the derivation identity \([\delta^k,y]=kS\delta^{k-1}\) to \(d_I\) directly. Thus the *actual* projected slope family is the affine family satisfying this scalar equation:
\[
 ( [d_J,y]D_I-[d_I,y]D_J ) L =(\gamma_I-\gamma_J)/2 .
\]
The leading degree of this last operator is \(m-1\) (and it annihilates lower degree). It follows that the projected family is one coset of polynomials of degree at most \(m-2\), with a prescribed coefficient at degree \(m-1\). Both seeds can then be chosen separately by the two-point interpolation equations, and the divided-difference condition supplies the remaining point. In particular **the pure eigen-slope \(L=0\) is possible iff \(\gamma_I=\gamma_J\)**, not automatically.

The difference of slope defects for separately chosen lifts cannot be read from the two triples alone: each single triple allows any \(L\in K\), because the remaining intercept equation is soluble in \(K'\). On a line shared by both triples the high coefficient is fixed by the two constant carries, and the lower degrees can vary. This both answers the slope question and distinguishes a genuine comparison after cancellation from merely checking the cross-multiplied equation.


## If only the slope is shared, not the intercept

In the original field \(K\), the single-triple line equation has a solution for \(M\) iff its right side after moving \(yD_I L\) has degree at most \(p-3\), since \(D_I\) has image exactly that space. The degree-\((p-2)\) output of \(yD_I L\) is just the leading coefficient of \(L\), because \((p-1)(p-2)/2=1\) in the residue field. The carried right side has degree-\((p-2)\) coefficient \(1/2\). Thus the **same** slope condition \([y^{p-1}]L=1/2\) works for every linked triple if each gets its own intercept. Sharing a slope therefore does not cause the old obstruction; sharing both slope and intercept does. Over \(K'\), each independent intercept equation is soluble for every \(L\in K\), including \(L=0\). This answers the separate-intercept variant without changing any of the marked phase addresses.

## The three balanced cuts in the \(p=7\) packet

Take \(g=3\), the integer representatives \(0\le n_t<42\) with \(n_t\equiv t\bmod7,\ 3^{n_t}=1+t\bmod7\). For \(t=0,\ldots,5\) these are \(0,8,37,10,11,33\), so the cyclic address order is \(0,1,3,4,5,2\). The three balanced \(3+3\) partitions into two cyclic arcs all require a slope change even on the longer clock:

| Triples | \((\gamma_I,\gamma_J)\) | \(m\) |
|---|---:|---:|
| \(012\mid345\) | \((0,3)\) | 3 |
| \(013\mid245\) | \((6,0)\) | 5 |
| \(025\mid134\) | \((6,2)\) | 3 |

Among all ten unordered disjoint triple pairs, the three non-arc partitions \(015\mid234,\ 024\mid135,\ 035\mid124\) do permit the pure eigen-slope. Thus cutting a cycle in two places and merely allowing two independent seeds on arbitrary sets are different models even in the enlarged field. The values use \([a]\equiv a^7\bmod49\) in the displayed formula for \(\gamma\).

Related tests: the [movable phase-address schedule](https://github.com/eliottcassidy2000/absolute-shtuka/blob/56a36d2797cd582f90c55d70043c8dcc05ecabf1/notes/project11-witt-longer-clock-teichmuller-phase-budget.md) explains why \(h_t\) must stay in each carry; the [full Hesse defect torus](https://github.com/eliottcassidy2000/math/blob/f7a5553fbf7f71b4c318df693dc9666fec9f77a0/research/project11_q4_hesse_defect_torus_and_ten_coded_reads.md) likewise separates a digit image from a chosen observer; and the [fixed-core Helly test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8baacfc230090a62237e95d541795feaa8c8e7ef/notes/project11-signed-fixed-core-helly-sharp-last-factor.md) keeps track of the last shared variable even when all other choices are free. These are local calculations, not a claim about the Lean-selected slope.
