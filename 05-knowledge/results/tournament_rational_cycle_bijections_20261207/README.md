# Cycle-preserving tournament charts: 7/4, 29/16, 63, and a signed six

**Scope.** These are bijections of specified marked dynamical systems, not a bijection between all tournaments and rational quadratic cycles. The two small arithmetic cycles come from [Morton–Raianu](https://arxiv.org/html/2105.07435v5) and the [quadratic cycle recorded by Stoll](https://arxiv.org/abs/0803.2836). The latter exists over a quadratic field; Stoll's general rational period-six exclusion is conditional, unlike the rational period-four and period-five exclusions cited there. This note builds on the repository's [mod-29 Fibonacci clock](https://github.com/eliottcassidy2000/math/commit/f710e40cfbf469ade0db4a9fa61dd52133be2ff5), [one-sign quadratic lift](https://github.com/eliottcassidy2000/math/commit/edb55cf32ec5298cbf5b24272af844d19ce9c21c), [finite-field 64-clock](https://github.com/eliottcassidy2000/math/commit/fad229e842e6ddf6ed8f263a410520e59830f740), and [marked continuation work](https://github.com/eliottcassidy2000/math/tree/a6ca2a54fe3803dd89759bb1421fa4170792daa9/05-knowledge/results/twenty_four_attachment_relays_20261207). The finite integer replay is `python replay.py`.

## 1. One marked triangle, three forward clocks

Let \(Q=\{1,2,4\}\subset \mathbb Z/7\). In the Paley tournament \(P_7\), the directions are \(i\to j\) when \(j-i\in Q\). The induced arrows on \(Q\) are exactly \(1\to2\to4\to1\), i.e. \(j\mapsto2j\). The following table **preserves that same forward arrow**, not only orbit lengths. Let \(\zeta\) be a primitive seventh root, with superscript inverses read modulo 7.

| Chart | Image of \(j\in Q\) | Forward map |
|---|---|---|
| Chebyshev | \(\zeta^j+\zeta^{-j}\) | \(x\mapsto x^2-2\) |
| Parabolic at \(7/4\) | \(-1/2-\zeta^{j^{-1}}-\zeta^{-j^{-1}}\) | \(x\mapsto x^2-7/4\) |
| Rational at \(29/16\), reduced mod 29 | \(24^{3j}\bmod29\) | \(x\mapsto x^2\), the reduction of \(x^2-29/16\) |

For the middle row put \(t=\zeta^j+\zeta^{-j}\); its polynomial is \(m(t)=t^3+t^2-2t-1\). Doubling is \(D(t)=t^2-2=-1/(t+1)\). Its inverse is \(R(t)=-(t+1)/t=1-t-t^2\). Then \(f_{-7/4}(-1/2-t)=-1/2-R(t)\), so the inverse on the exponent in the middle row is forced. The return multiplier there is \(8m(-1/2)=1\). Removing the inverse from this table entry gives the **converse** tournament, not the same directed chart.

The orientation loss here is arithmetic, not just notational: no rational function over \(\mathbb Q\) defined on these three points can conjugate the two algebraic cycles forward. In \(K=\mathbb Q(\zeta+\zeta^{-1})\) the Chebyshev step is the nontrivial order-three Galois action \(D\); the parabolic step is its inverse. A rational function over \(\mathbb Q\) must commute with that action, whereas a forward conjugacy must intertwine it with its inverse. The affine coordinate change instead conjugates to the backward step. Over finite fields the Frobenius on the trace labels is \(j\mapsto p j\bmod\{\pm1\}\) at \(p\ne7\): the cubic splits for \(p\equiv\pm1\bmod7\), and otherwise the two classes of nonsplit primes turn in opposite directions.

At 29 the old Fibonacci eigenvalue 24 has order seven. The six nonidentity powers split into the actual rational orbit \((20,23,7)\) and its reciprocal orbit \((16,24,25)\). Passing to \(\lambda+\lambda^{-1}\) identifies them *point by point*. The last chart in the table chooses the actual rational sheet, the exponent coset \(3Q\). This is a Paley tournament on **exponents over 7**, not a Paley tournament on the residue field of order 29. With this normalization the middle row reduces to \((25,7,11)\), and \(x\mapsto2x^2+18x+2\bmod29\) sends it to \((20,23,7)\) respecting forward steps. The polynomial is an intertwiner **on these three points**, not a global conjugacy of the quadratics.

## 2. All marked rational triples and their arithmetic arrows

For a marked cycle \((x_0,x_1,x_2)\) of \(x^2+c\), set \(a_i=x_i+x_{i+1}\) and \(d_i=x_{i+1}-x_i\), indices modulo three. Then \(d_{i+1}=a_i d_i\), and \(d_0+d_1+d_2=0\). Hence the exact marked parameterization is
\[
t=a_0,\qquad (a_0,a_1,a_2)=\left(t,-\frac{t+1}{t},-\frac1{t+1}\right),\quad t\in\mathbb Q\setminus\{0,-1\}.
\]
Conversely solve these three linear sums for the \(x_i\) (e.g. \(2x_0=a_0+a_2-a_1\)). The difference ratios verify that the three expressions \(x_{i+1}-x_i^2\) coincide. The points are distinct because \(t^2+t+1\ne0\) over \(\mathbb Q\). Rotation of the mark is \(R(t)=-(t+1)/t\). Thus this is a bijection on marked cycles, and dividing by \(R\) gives the unmarked oriented cycles. Substitution gives
\[
c=-\frac74-\frac14\left(\frac{t^3+t^2-2t-1}{t(t+1)}\right)^2 .
\]
At \(t=1\) the difference from the parabolic parameter is \(1/16\), giving the old \(-29/16\); the root locus of the numerator is precisely the cyclotomic cubic from §1. There is no rational marked parameter at \(-7/4\).

At a good prime \(p\equiv3\bmod4\), use the actual reductions of \(x_i\) in the Paley tournament on \(\mathbb F_p\). The three forward-arrow signs are \(\chi(d_i)\). Then
\[
\chi(d_{i+1})/\chi(d_i)=\chi(a_i).
\]
Thus the induced three vertices form a directed triangle exactly when **all three pair sums are squares**. Otherwise the triangle is transitive, and the one positive pair-sum character locates the equal adjacent arrow signs. For \(t=1\) the pair sums up to rotation are \(1,-2,-1/2\); among the good \(p\equiv3\bmod4\), the triangle is cyclic exactly at \(p\equiv3\bmod8\), though its orientation need not match forward iteration. In particular at 7 the actual reduction is transitive, not the exponent-chart triangle of §1.

More generally let \(W\) be the span of \([t]\) and \([-(t+1)]\) in the rational squareclass group, of rank \(r\). If \([-1]\in W\), cyclic reduction never occurs at a good \(p\equiv3\bmod4\). Otherwise the relative density is \(2^{-r}\), by distribution of the independent quadratic characters in prime residue classes (Dirichlet). This classifies exactly the three **relative arrow signs**, not the overall direction on a cyclic triangle. Even testing all good primes for those relative signs is not faithful to the rational dynamics: \(t=x^2,\ t+1=2y^2\) makes the same pair-sum squareclasses as \(t=1\). The Pell solutions \((x,y)=(1,1),(7,5),(41,29),\ldots\) give \(t=1,49,1681,\ldots\); each orbit of \(R\) has only one positive parameter, so these are distinct cycles. This is an explicit information loss, stronger than losing a count at a single prime.

## 3. Six is a sign in transport, and four vertices can read it

For \(f(x)=x^2-71/48\), starting at \(-1+\sqrt{33}/12\), the numerators in \((a+b\sqrt{33})/12\) are
\[
(-12,1),\ (-3,-2),\ (-6,1),\ (-12,-1),\ (-3,2),\ (-6,-1).
\]
Index the six points by \((i,\epsilon)\), \(i=0,1,2\), using the first three listed plus their conjugates. The exact step is
\[
(0,\epsilon)\mapsto(1,\epsilon)\mapsto(2,\epsilon)\mapsto(0,1-\epsilon).
\]
In particular Galois conjugation is the third iterate; reducing at a good inert prime gives this Galois action as Frobenius, not periodic points in the prime field. The original rational three-cycle has pair-sum product \(+1\). For the six-cycle the three conjugate-pair sums in the table are \((-2,-1/2,-1)\), product \(-1\): \(f(u)-f(v)=(u-v)(u+v)\) multiplies the sheet difference by exactly \(-1\) on a circuit.

Make three two-vertex fibers over a directed triangle. Orient every inter-fiber arrow by the phase triangle, and leave the three internal arrows as independent bits. The step above induces on the eight choices
\[
(b_0,b_1,b_2)\mapsto(1-b_2,b_0,b_1).
\]
It has orbits of sizes six and two. Its six-orbit is \(000,100,110,111,011,001\). In particular a board with exactly one defective arc under the step exists; a zero-defect board would require a fixed mask, impossible. This is the cut/tournament form of a nontrivial two-sheet return, not an involutive automorphism of a single tournament.

The same eight masks are **exactly** the labeled apex contact words of a four-vertex tournament with the other three vertices fixed as a directed triangle. The physical a priori choices are which of those three vertices the apex beats. Its Hamiltonian count is 3 if the word is constant and 5 otherwise. On the six-orbit this reads \(3,5,5,3,5,5\), so counting alone literally divides the six-period by two. On the two-orbit the count is 5 throughout. This four-vertex family has a fixed three-cycle, not a fixed Hamiltonian spine; the eight contact words and the eight spine tilings are different bases, and no equality of their path spectra is asserted.

## 4. The 7→21→63 tower: how many arrows must change?

On \(\mu_{63}=\mathbb F_{64}^{\times}\), choose a generator and read squaring as the exponent permutation \(\sigma(x)=2x\bmod63\). CRT projects onto \(P_7\); \(2^3=1\bmod7,\;2^3=-1\bmod9\). Thus the third iterate fixes seven vertices and swaps the other **56** in 28 pairs. This agrees with the field norm \(\mathbb F_{64}^{\times}\to\mathbb F_8^{\times}\), which has nine-element fibers. The eight six-cycles projecting nontrivially onto the two phase triangles have the **identical signed step** to the \( \sqrt{33}\) cycle above (with a chosen phase and sheet). One additional six-cycle projects to the fixed phase; thus there are nine six-cycles total. A concrete bijection for the eight is \(f^j(x_0)\mapsto \gamma^{2^j e}\) for any exponent \(e\) with nonzero mod 7 and nonzero mod 9, where \(\gamma\) is the chosen generator. For example \(e=1\) works. The six-cycle bijection is a finite orbit correspondence, not a field embedding of \(\mathbb Q(\sqrt{33})\) in \(\mathbb F_{64}\).

**Defect lemma.** For any vertex permutation \(\sigma\), the least number of arrows that must change from a tournament \(T\) to \(\sigma T\) is exactly the number of **even vertex cycles** of \(\sigma\). To see this, consider each orbit of unordered pairs. Transport an arrow along its orbit. If the first unordered return fixes both endpoints, there is no defect; if it interchanges them, an odd number of defects is required and one is sufficient. Interchange can only happen for antipodal pairs in a single even vertex cycle. Such pairs make exactly one unordered orbit per even cycle. These choices are independent. In the CRT boards one may *also* prescribe all arrows between different mod-7 fibers by \(P_7\) without raising the optimum, because that prescription is equivariant and every obstruction lies within a fiber.

| board | cycle type of squaring on exponent labels | min flips | min flips if cyclic-translation invariant |
|---|---|---:|---:|
| 7 | \(1^1 3^2\) | 0 | 0 |
| 21 | \(1^1 2^1 3^2 6^2\) | 3 | 21 |
| 63 | \(1^1 2^1 3^2 6^9\) | 10 | 126 |
| 189 | \(1^1 2^1 3^2 6^9 18^7\) | 17 | 567 |

The general family \(N=7\cdot3^r\) has minimum \(7r-4\) for \(r\ge1\), by counting doubling cycles of each additive order. The order of 2 modulo \(3^j\) is \(2\cdot3^{j-1}\) (e.g. \(v_3(4^m-1)=1+v_3(m)\)). Pure \(3^j\)-order contributes one even cycle at each \(j\); mixed \(7\cdot3^j\)-order contributes two at \(j=1\) and six per higher \(j\). For the circulant restriction the relevant sign orbits are the nonzero differences modulo reversal. For pure \(3^j\)-order, a half turn sends a difference to its negative, so one difference pair must fail and that costs \(N\) arrows. For mixed differences it never reaches the negative, since doubling mod 7 has odd order. This proves the last column and its general value \(rN\); one can again retain the prescribed quotient arrows. For an optimal unrestricted first-step chart at 63 the six distances \(d(T,\sigma^jT)\) are \((10,18,28,18,10,0)\); the 28 is the unavoidable defect of the involution independently of the choice of optimal chart. The profile follows from a single defect on each bad pair orbit of length 1 or 3, and equality on all other pair orbits.

**What is left.** At 7 a directed triangle suffices; the transition to 21 and 63 requires keeping the return sign (and, if demanding translation, its closure across all translates). The four-vertex apex mask exposes why keeping only the observable 3 or 5 hides that sign. These are explicit instances of relative-frame transport and distinguish the original rational vs quadratic labels. None implies that the spectrum holes 7 and 21 have a periodic explanation or that Moore nonexistence follows. A focused next question is whether the \(7r-4\) defect bags can be moved, retaining their signed return profile, to give reliable control of the *absolute* Hamilton count under width growth.

## 5. Why \(63,16,65\) is also the exact geometry of a sixth return

The Chebyshev semiconjugacy \(q(z)=z+z^{-1}\) satisfies \(q(z^2)=f_{-2}(q(z))\). Over characteristic zero, every finite point fixed by the \(k\)-th iterate has a preimage \(z\ne0\), with \(z^{2^k}\) either \(z\) or \(z^{-1}\). Thus the two sheets are **exactly** \(\mu_{2^k-1}\) and \(\mu_{2^k+1}\), each taken modulo inversion. Their intersection consists of \(z=1\). They have \((2^k-1+1)/2\) and \((2^k+1+1)/2\) trace points, giving \(2^k\) total distinct solutions. For even \(k\) the parameters automatically give a primitive right triangle
\[
(2^k-1,\;2^{1+k/2},\;2^k+1).
\]
At \(k=6\) the two rails are 63 and 65, the even leg is 16, and the number of fixed points of the sixth iterate is 64. Here the same numbers result from the two **signed equations** \(z^{64}=z\) and \(z^{64}=z^{-1}\), not merely from factoring \(65^2-63^2\).

For **exact** period-six traces the two sheets are very different:

| roots-of-unity sheet | additive exponent orders supporting exact period six | number of trace six-cycles | lift back to roots |
|---|---|---:|---|
| \(\mu_{63}\) | \(21,63\) | \(1+3=4\) | two separate six-cycles per trace cycle, sixth return preserves the sheet |
| \(\mu_{65}\) | \(13,65\) | \(1+4=5\) | one twelve-cycle per trace cycle, sixth return exchanges the sheets |

The trace period on an element of order \(d\) is the least \(j>0\) with \(2^j\equiv\pm1\bmod d\); there are \(\varphi(d)/2\) traces at order \(d>2\). This proves the table. The **nine** raw six-cycles of the 63-clock are not these nine Chebyshev six-cycles: eight raw cycles pair into four, the ninth (at order nine) drops to period three, and the 65-sheet supplies five new six-cycles. On the 65 side, the exchange after six steps is the same nontrivial return sign as in the fourth-vertex contact chart from §3, with a longer base.

This starts already one rung lower, at **7 and 9**: the nonidentity seventh roots give two separate three-cycles above one trace triangle, and the primitive ninth roots give a single six-cycle above a different trace triangle. A direct bijection transporting **both** the forward step and the sheet involution is \(f^j(-1+\sqrt{33}/12)\mapsto\eta^{2^j}\) for \(\eta\) a primitive ninth root, since \(2^3\equiv-1\bmod9\). This is the same return diagram as the rational three-cycle and the conjugate six-cycle, with the two possible return signs realized in a single rational map \(x^2-2\) on algebraic points. It does not identify the fields or claim a rational six-cycle over \(\mathbb Q\).
