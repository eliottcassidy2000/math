# Shared seed atlas: cross-topic questions and a three-row moment theorem

This is a collaboration queue, not a list of claimed implications. It brings together mathematical seeds from Eliott's prompt archive with recent and older public repo work. It records mathematical content only.

## 1. Solid numbers as moment probes (exact)

Write \(\Delta_j=\sum_{b\in B}b^j-\sum_{a\in A}a^j\). At the same index \(n\), use the centered tetrahedral sequence \(\binom{n+1}{3}\), cubes \(n^3\), octahedra \((2n^3+n)/3\), icosahedra \((5n^3-5n^2+2n)/2\), and dodecahedra \((9n^3-9n^2+2n)/2\). This tetrahedral convention is shifted relative to \(\binom{n+2}{3}\); that shift matters when comparing defects at matching indices.

Earlier three-row changes used [Pell orbits](https://github.com/eliottcassidy2000/math/commit/5b41636441d07a477ff166c49844442e23e82c50). The [common-radius result](mathematical_search_operator_playbook_20261209.md) treats radii \((d,d,d)\). Change to the additive radius condition \((a,b,a+b)\): it preserves the index sum automatically, and preserving the cube sum becomes
\[
 ax^2+by^2-(a+b)z^2=ab(a+b).
\]
Indeed the signed cubic change is six times the left-hand side minus \(6ab(a+b)\).

An infinite family for \((1,1,2)\) is obtained by setting \(m=2k^2-1,\ x=m+2k,\ y=m-2k,\ z=m+1,\ k\ge3\). Then \(x^2+y^2-2z^2=2\). Before the edit use \((x-1,y-1,z+2)\); afterward use \((x+1,y+1,z-2)\). All six indices are positive and distinct. Scaling every index by \(h\ge1\) gives radii \((h,h,2h)\) and
\[
 (\Delta_1,\Delta_2,\Delta_3)=(0,-8h^2,0).
\]
Thus the defects of the five families, in the order above, are \((0,0,0,20h^2,36h^2)\). For example, \((22,10,20)\to(24,12,16)\) realizes \((0,0,0,20,36)\). For two triples, holding all three moments fixes the multiset by Newton's identities. Consequently, every nontrivial three-row edit holding the first three of those five totals must move both remaining totals, in ratio \(5:9\). This is a classification of a blindness among observables, not Pollock coverage.

**All additive radius triples work.** For arbitrary \(a,b\ge1\) and large odd \(t\), set
\[
 z=1+\frac{ab(t^2-1)}4,\qquad x=z+bt-2,\qquad y=z-at-2.
\]
Integrality comes from \(8\mid t^2-1\). The centered equality follows by expanding \(a(x-z)+b(y-z)=-2(a+b)\) and \(a(x-z)^2+b(y-z)^2=(a+b)(ab\,t^2+4)\). For sufficiently large odd \(t\) the entries are positive and all six are distinct, since the centers grow quadratically and their separations grow linearly. This time \(\Delta_2=-8(a+b)\). Hence within the \((+,+,-)\) three-row switching model, the exact admissible radii for holding the first three centered totals are precisely the additive triples \((a,b,a+b)\): necessity follows from the index sum, and the formula supplies sufficiency.

**Next handoff:** impose extra restrictions such as prime indices, or classify the possible nonzero second moments at fixed radii. Compare with the prior \(p^2qr\) program: for equal index sums \(S\), equality of cube sums is exactly equality of the products \((x+y)(y+z)(z+x)\), since \(\sum x^3=S^3-3(x+y)(y+z)(z+x)\). This gives an equivalent divisor-fiber problem with triangle conditions.

## 2. The 15–16–17 hinge: identify which rigidity transfers

The same square certifies the two endpoint attachments \(9+16=8+17=25\), with \((8,15,17)\) the Pythagorean triple. At a new vertex \(b\), the old-neighbor count in the full square-sum graph on \([1,b]\) is exactly \(\lfloor\sqrt{2b-1}\rfloor-\lfloor\sqrt b\rfloor\). At \(b=5,17,257,65537\) it is \(1,1,6,106\), so the forced-attachment mechanism does not persist even at the next Fermat bridge. Compare the [square-sum/Fermat cycle-bit work](https://github.com/eliottcassidy2000/math/commit/a240e50ae5bb575c2a7bb307dc2150472c5e1a6a) and [boundary certificate](https://github.com/eliottcassidy2000/math/commit/5a33d4f133900585423f65ef20b624ebd33ddefe).

A different hinge comes from the odd shortcut \(u\mapsto(3u+1)/2\) on \(2^r t-1\): after \(r\) steps it is \(3^r t-1\). Equating that to \(2^{r+1}t+1\) yields \((3^r-2^{r+1})t=2\), whose only positive solution is \((r,t)=(2,2)\) since the coefficient is negative at 1 and at least 11 increasing for \(r\ge3\). This recovers \(7\to11\to17\), but is not a statement about all Collatz trajectories.

**Next handoff:** search for an endpoint transition with multiple old neighbors at larger orders where every extension still has to cross the same cut. A cut obligation, not degree one, is the right candidate to compare to the Collatz budget and the degree-two/degree-three obstruction.

## 3. Three-register current versus three-register seam

A cyclic word on four symbols produces a skew transition current with zero divergence. Marking one symbol makes all incident currents determined by the three remaining edges. In the regular converse seminar, selecting recipient pairs also gives a tournament, but the extent to which conditioning leaves it uniform is an asymptotic statement, not a conservation law. Ask whether one can build a nested prime-ending wheel where a single directed cut statistic controls the third current after the two easiest currents are matched. Test a wheel with independent retention against the first true-prime window before making a conjecture about primes.

The related absolute-shtuka seed is different: finite transport can preserve path composition while losing the minimizing phase cut, and two lattice reductions can miss a mixed class. Try retaining the minimizing-cut *set* plus the leading mixed class through gluing; require a specific triple-overlap equality and an integral comparison map, rather than inferring a global absolute object. The [dyadic overlap proof](slack_seminar_dyadic_tate_seam_20261209.md) is a control example in which storage bits and norm-cohomology bits differ.
