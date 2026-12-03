# The divide-by-six Collatz bridge and two Pollock edits

## 1. What every other table retains

The centered address \(m=4n+\epsilon\), \(\epsilon=\pm1\), labels the two signed magnitude sheets. On each sheet, retain only the tables with odd \(n\), exactly every other table of that sheet, and contract each successive halving after an odd step. This is the standard odd-only first-return map
\[
 U_\epsilon(n)=(3n+\epsilon)/2^{v_2(3n+\epsilon)}.
\]
The actual outgoing arc of a discarded even site was a halving; the compressed graph does not simply replace that edge by an inverse formula. On a fixed sign sheet, a positive odd child \(y\) has inverse candidates \((2^k y-\epsilon)/3\) for \(k\ge1\) satisfying the integrality and positivity guards. Hence \(3\nmid y\) for every odd child, so its two possible classes are exactly \(y\equiv\pm1\bmod6\). These are also the prime-wheel classes above 3, not a primality criterion.

In particular each \(y>1\) in those classes has the unique shallow cross-sign bridge
\[
 (4d+\epsilon)\xrightarrow[\text{one halving}]{3n-\epsilon}
 y=6d+\epsilon
 \xleftarrow[\text{two halvings}]{3n+\epsilon}(8d+\epsilon).
\]
Indeed the two odd numerators are \(2y,4y\). Thus \(d=(y-\epsilon)/6\) is the **address of the pair**, not the predecessor itself. This is the [earlier signed table clock](../chanpak_collatz_norm_clock_20261115/TABLES.md) read backwards. For example child 5 has address \(d=1,\epsilon=-1\), and comes from 3 on the plus sheet and 7 on the minus sheet. Child 7 has the same \(d\) with opposite sign and comes from 5 on the minus sheet and 9 on the plus. For each fixed \(d\), \(6d-1,6d+1\) is the only possible twin-prime form above \((3,5)\), whether or not either child is actually prime.

## 2. The same address gives a two-unit octahedral edit

Write \(F(j)=(j^3-j)/6=\binom{j+1}3\) and \(O(j)=(2j^3+j)/3=4F(j)+j\). For one reflected address,
\[
 F(6d+1)-F(6d-1)=36d^2,\qquad
 O(6d+1)-O(6d-1)=144d^2+2.
\]
Thus if \(a^2+b^2=c^2\), send the signs at addresses \(a,b\) from minus to plus and the sign at \(c\) from plus to minus. The three squared costs cancel exactly, preserving the tetrahedral total but increasing the octahedral total by **2** with the same row count. Example \(3,4,5\): \((17,23,31)\to(19,25,29)\) keeps tetrahedral total 7800 and sends 31271 to 31273 on the octahedral side. Additional untouched rows can be carried without changing the calculation. Two disjoint triples and one untouched row yield two independent switches on seven rows with octahedral offsets \(0,2,2,4\) at one common tetrahedral height.

For an actual all-prime instance the least primitive hypotenuse is \(313\). Its triple \((25,312,313)\) gives
\[
 (149,1871,1879)\to(151,1873,1877).
\]
All six indices are prime; they are three genuine twin-prime pairs, and all six are odd Collatz children in their respective sign lanes. Tetrahedral total is \(2,197,846,300\) and octahedral total goes from \(8,791,389,099\) to \(8,791,389,101\). The verifier uses Euclid's primitive triple parametrization, whose \((m,n)\) have \(m^2+n^2\le313\) for the finite minimality check, and trial division. Scaling the Pythagorean triple gives arbitrary large exact edits without promising that all six indices stay prime.

## 3. To make a unit edit, leave the odd wheel

Every fixed-size list of indices prime to six keeps the parity of \(\sum j\); if \(F\)-total stays fixed, \(O\)-total can change only by an even number. There is an infinite family of **positive two-row unit edits** as soon as an even index is allowed:
\[
 (2u^2-u-1,\ 2u^2+u-1)\longrightarrow(2u^2-1,\ 2u^2),\qquad u\ge2.
\]
To derive it, let the old index sum and absolute difference be \(S,x\), and prescribe the new sum \(S+1\) and difference 1. The sum of the pair's cubes is \((S^3+3Sx^2)/4\). A fixed tetrahedral total requires that the cubes increase by one, which simplifies to \(x^2=S+2\). Taking \(x=2u\) gives exactly the displayed positive family. Since \(O=4F+j\) and the index sum increases by one, \(O\) increases by one. First example \((5,9)\to(7,8)\) keeps \(F=140\) and sends \(O:574\to575\). This classifies that one specific two-row form (consecutive target indices and sum change one), not all unit edits.

These are same-term-budget repairs, unlike replacing each octahedron by several tetrahedral rows. Neither specifies an arbitrary initial height or proves tetrahedral five-term or octahedral seven-term universality. See [Brady's eventual seven-term theorem](https://arxiv.org/abs/1509.04316) and the [existing Pollock center and middle-axis work](../pollock_middle_axes_20261203/).

## 4. Primes sample every finite odd-start clock, not the infinite orbit

For the standard plus shortcut \(T(n)=n/2\) on evens and \((3n+1)/2\) on odds, every word of \(k\) parity bits is a unique residue class modulo \(2^k\). Indeed two inputs differing by \(2^k\) keep the first \(k\) bits and their \(k\)-th iterates differ by an odd number (their difference has been divided by 2 exactly \(k\) times and multiplied by an odd power of 3). This separates the two next lifts and proves the assertion inductively. Thus every finite word starting odd occurs at infinitely many rational primes by [Dirichlet's theorem](https://sites.math.rutgers.edu/~sg1108/Dirichlet.pdf). This even lets prime seeds follow arbitrarily long all-odd increasing prefixes. It does **not** show a prime reaches each prescribed composite seed, or that convergence for primes implies convergence for composite seeds.

The structural comparison with [RH](https://www.claymath.org/millennium/riemann-hypothesis/) is that the prime tests supply exact local symbols but the global conclusion concerns their organization. After taking logarithms, a fixed-sign accelerated Collatz orbit obeys
\[
 \log(n_r/n_0)=r\log3-\Big(\sum k_i\Big)\log2+\sum_i\log(1+\epsilon/(3n_i)).
\]
The Euler product gives a different additive ledger \(\log\zeta(s)=\sum_{p,j\ge1}p^{-js}/j\) in \(\Re s>1\). For Collatz the missing input is trajectory control of the valuation and correction ledger; for RH it is analytic control of a sum over primes and prime powers extending far beyond the half-plane of absolute convergence. No individual Euler factor has a critical-line zero test that suffices for RH, and no equivalence is asserted. See [Lagarias](https://cecm-wayback.dcr.sfu.ca/organics/papers/lagarias/index.html).

Run the [exact checker](check.js) with Node.js.
