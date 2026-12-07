# A Gauss-circle phase atlas for the decimal Pell clock

December 7, 2026. Extends [the Pollock circle census](../pollock_gauss_circle_gap_spectrum_20261129/README.md), [the Ramanujan 19-adic projection](../ramanujan_pell_divisor_frontier_20261207/CM19.md), and [the exact-power gate](POWER-GATE.md). This is a literal local transport followed by an exact global count of what that transport *permits*, not a claim about sharpening the classical Gauss circle exponent.

## 1. The Pell move becomes a Gaussian rotation at 19

At \(q=19^e\), take the unique root \(s_e\) of \(s_e^2=-10\bmod q\) congruent to 3 modulo 19 (existence and uniqueness by the simple-root lift). The change of coordinates
\[
 u+v\sqrt{10}\longmapsto u+i s_e v
\]
is a ring isomorphism modulo \(q\) carrying \(u^2-10v^2\) exactly to the Gaussian circle norm. It sends the decimal step \(\lambda=19+6\sqrt{10}\) to \(19+6s_e i\), which is \(-i\) mod 19. The marked state \(A=32+10\sqrt{10}\) becomes \(13+11i\bmod19\). Its ordered orbit over the base is
\[
 (13,11),(11,6),(6,8),(8,13).
\]
So the period-four shadow of Ramanujan's order-24 unit really is a quarter-turn in the local circle coordinates. At higher powers it is a quarter-turn modulo 19 together with a nontrivial lift: \(\lambda^4-1=(\lambda^2-1)38\lambda\), with exact 19-adic valuation 1 (the first factor is a unit). The order modulo \(19^e\) is therefore \(4\cdot19^{e-1}\), by ordinary binomial lifting at an odd prime.

The norm-24 shell has \(20\cdot19^{e-1}\) states: the nonzero norm over \(\mathbb F_{19^2}\) is onto with kernel size 20, and each smooth shell point has 19 lifts per step. Since \(A\) is a unit, no extra period is lost. The full local shell is a torsor for its norm-one group, and *its quotient by the Pell step has exactly five classes at every depth*. At level one these are five four-cycles; higher precision lengthens the cycles without adding new classes. This five is an index, not the size of the orbit or of the ambient state set. The least return of the marked state on the whole Ramanujan divisor-record host still comes from the preceding CRT calculation; this local chart is redundant for that return length, not for its phase.

### General quarter-turn criterion

For \(\lambda_b=(b+\sqrt{b^2+1})^2\), take any odd prime \(p\mid 2b^2+1\). Put \(d=b^2+1\), \(t=v_p(2b^2+1)\). Modulo \(p\), the number \(-1/(2b)\) is a root of \(-d\), and it lifts uniquely to \(s\) modulo all \(p^e\). In the Gaussian coordinates \(\sqrt d\mapsto si\), the step is \(-i\bmod p\). Since \(\lambda_b^4-1=(\lambda_b^2-1)\,2(2b^2+1)\lambda_b\), its order is \(4p^{\max(0,e-t)}\). On any unit-norm shell (norm coprime to \(p\)), the number of orbits is consequently
\[
 \frac{p-(-1/p)}4\,p^{\min(e-1,t-1)}.
\]
Indeed the unit-norm kernel has \(p-1\) points in the split case and \(p+1\) in the inert case, and a factor \(p\) at each higher level. Thus the count of phase classes stays constant if the trace has a simple \(p\)-factor; greater trace valuation creates additional classes before stabilizing. For example \(b=2,p=3\) has trace \(18\), hence one orbit mod 3 but three mod \(3^e\) for \(e\ge2\). For \(b=3,p=19\) it is five immediately and forever.

## 2. The old Pollock cards read the phase via two moments

The earlier construction associates a card to an odd positive pair \(a\le b\), with shell \(S=a^2+b^2\) and move gap \(h=ab\). This pair is determined by \((S,h)\), not by \(S\) alone. We must keep both axes here.

For a modulus \(q=19^e\), let the decimal-compatible cards be the pairs whose reductions belong to the Pell seed orbit or to its conjugate under \(i\mapsto-i\). Equivalently,
\[
 S\equiv24\pmod q,\qquad h\equiv\pm10\pmod {19}.
\]
At the base level the two conditions imply \((a+b)^2,(a-b)^2\) are \(6,4\) in some order. These give exactly the eight points of the square-symmetry orbit of \((13,11)\), i.e. two different rotation orbits. At higher levels the Pell orbit exhausts all lifts of its own four base points on the shell by the orbit length calculated above; the same holds for its conjugate. The two branches have no axes or diagonals even modulo 19. Independent modular checks of the orbit, norm shell and moment masks for \(e=1,2,3\) gave orbit lengths \(4,76,1444\); shell sizes \(20,380,7220\); and unoriented phase mask sizes \(8,152,2888\).

The smallest compatible odd positive pair at \(e=1\) is \((11,13)\): the signed residue types have least positive odd representatives 11 and 13. It gives \(S=290,\ h=143\); the two reconstructed coordinates \(b+a,b-a\) are **24 and 2**. Nothing in this does away with the \(2^\mathrm{nd}\) moment; it is precisely the full two-moment chart that reads both.

Define \(N(X;z,m)\) as the number of all lattice points of squared radius at most \(X\) in the residue class \(z\bmod m\). The card census is exactly
\[
 C_e(X)=\tfrac18\sum_z N(X;z,2q),
\]
where \(z\) ranges over the \(8\cdot19^{e-1}\) classes of odd-odd lifts of the phase mask. No diagonal term is needed on this restricted family. Each summand is a translated lattice disk, with count \(\pi X/(2q)^2+O(\sqrt X/q+1)\) by a unit-cell boundary estimate, uniformly in its translate. Hence
\[
 C_e(X)=\frac{\pi X}{4\cdot19^{e+1}}+O(\sqrt X/19+19^{e-1}).
\]
For fixed \(e\) this gives the exact leading density; at jointly growing \(e\) the stated error must actually be smaller than the main term to use it as an asymptotic. In particular this does not identify a finite congruence test with an exact integer landing. The genuine Gaussian shell \(S=24\) is **empty**: modulo 3 both coordinates would be divisible by 3, but 9 does not divide 24. It nevertheless has compatible modular cards for every \(19^e\), and infinitely many physical Pollock cards for each finite \(e\). The obstruction at 3 is for this exact Gaussian norm, not for the indefinite Pell norm or for the Mordell curve.

## 3. What the synthesis retains

The full Pollock circle transfer counts lattice points; the phase-restricted version counts a finite union of their translates. The Pell equation selects logarithmically many integer states in the corresponding real size window. The square–cube gate in the decimal square class selects just one, even though congruence information at any finite list of moduli recurs infinitely often. These are three different lifts: **phase, exact norm, exact algebraic shape**. One should test which lift a proposed exact selector actually certifies before trusting an abundance of witnesses at an earlier stage.
