# A second Frobenius action governs root-gate degree caps

The [finite root-gate rank test](https://github.com/eliottcassidy2000/math/commit/594e049c88b15b84098c364343e164008457685b) detects a common zero after the coefficient equations are imposed. Applying it across primes reveals two different Frobenius actions: one selects the roots of the **input**, and a second selects rational points of the **base locus of the denominator kernel**. Even when the input splits over Q, the frontier can vary on positive-density prime sets. A finite menu of fixed rational denominators can fail although a finite-field denominator with bounded degree exists at every good prime.

## The finite extension for the entire frontier

Fix a squarefree nonconstant f in Q[t], with any axis root removed from the set of eligible unit roots. For each nonempty subset S of its algebraic unit roots form
```
G_S=∏_(a∈S)(t−a),
K_S(a)=−a G_S'(a)·a f'(a)   (deg K_S<|S|).
```
The weight a f'(a) is the root gate from the fixed-axis repair; the same proof works for any fixed Galois-equivariant nonzero weights. Write r=|S|. For each pair 0≤u≤r−1, 0≤v≤r compute the coefficient-kernel space V_(S,u,v) of polynomials Q of degree ≤v with deg([K_S Q] mod G_S)≤u. If it is nonzero, let B_(S,u,v) be the monic gcd of any basis with its powers of t removed. Enlarge a splitting field of f to a finite Galois field L containing the roots of all these nonzero base-locus polynomials and their conjugates. The set is finite even if some B are constant. No further caps are needed: u≥r−1 admits Q=1, and v=r admits a correction of K_S^(-1) mod G_S by a scalar multiple of G_S at every residue prime.

For a sufficiently large unramified p and a representative σ of its Frobenius in L, take S=Fix(σ) on the algebraic nonzero roots of f. The exact frontier at that prime is:

* If S is empty, the gate is zero.
* If the appropriate V is zero, the cap is impossible.
* Otherwise, numerator cap p−1−r+u and denominator cap v are feasible exactly when σ fixes **no** root of B_(S,u,v).

Remove the finite set of denominator, rank-change and bad-reduction primes. Gaussian elimination and the polynomial gcd commute with all remaining reductions: a fixed nonzero pivot minor and each Bézout identity used to certify a gcd can be cleared once. Distinct nonzero algebraic roots remain distinct and nonzero after removing finitely many primes (also apply this to squarefree parts of B). Thus the fixed points of σ are precisely rational roots of each reduced polynomial. The finite rank/base-locus test now gives the claim: with no common rational unit root, at most p−1 proper hyperplanes cannot cover the denominator kernel over F_p. If one common root survives, the same named slope kills every denominator.

Consequently every joint cap pattern has density equal to its conjugacy-class mass in Gal(L/Q), by [Chebotarev's theorem](https://math.mit.edu/classes/18.785/2018fa/LectureNotes28.pdf#page=6). This is stronger than the Frobenius cycle type of f alone and makes no claim about primes selected by the Roth height argument.

## A fully split cubic whose frontier still changes

Take f=(t−1)(t−2)(t−3), so S={1,2,3} at every good prime and r=3. The K-table is (−4,−4,−36), with K=−4(2t−3)^2. At the lowest numerator cap p−4 (u=0), the unique denominator up to scale of degree ≤2 is
`Q₀=4t²−12t−1`,
since KQ₀≡36 mod f. Its discriminant is 160, square class 10. At good p, Q₀ is a torus unit on precisely the inert primes of Q(√10), of density 1/2, and fails on the split primes. The all-slope frontier has an extra quadratic extension even though the input splits over Q.

The full cubic cap table is explicit. At u=0 no v<2 works; v=2 works exactly on those inert primes; v=3 always works by adding c f to Q₀. At u=1, v=1 the kernel line is t−3, which has a mandatory marked root; v=2 works because Q₀ and [tQ₀] mod f span a base-point-free pencil (any common zero would also be a root of f, where Q₀ is nonzero). At u=2, Q=1 works. The replay checks the kernel ranks and mandatory-root test over 59 primes, with direct small-prime polynomial enumeration as an independent check.

## Why a bounded characteristic-zero menu is not the same thing

At the floor u=0 for a fully Q-split input, a *fixed finite rational-denominator menu*, chosen before the prime, works at all sufficiently large good primes **iff one allowed monomial already solves the floor equations over Q**. To see this, discard any menu entry whose rational remainder has a nonzero forbidden coefficient; it can become feasible only at finitely many primes. If none remaining is a monomial, each has a nonzero algebraic root. Infinitely many primes split completely in a compositum of the splitting fields of those menu entries. Outside finitely many exclusions, each denominator then has a unit root at those very same primes, so the menu fails simultaneously. Conversely a feasible monomial is a torus unit in all good reductions. This statement is for fixed rational polynomials, not a new denominator chosen over each F_p.

For the cubic even allowing an arbitrarily large fixed degree gives no such monomial: equality K(1)·1^j=K(2)·2^j over Q forces j=0, and K(3) then differs. Nevertheless a degree-three finite-field denominator works at every good prime. This is the useful distinction from the admitted [Euler repair bank](https://github.com/eliottcassidy2000/math/commit/64b9509b2c12a9bf6052423849ad69e2cf607fab): the Euler bank combines scalar units with a gcd, whereas a whole-torus denominator must avoid **all** named roots at once. None of this adds a terminal row or a common higher Witt lattice.

Archive routes: [root-gate Fourier moments](https://github.com/eliottcassidy2000/abstract-structures/commit/09f78024feb860c4532b4a2072b5941c3a153a4b) price the polynomial case; [named Newton repair](https://github.com/eliottcassidy2000/each-problem/commit/234a381f09e00ca19f33a073957805771062b023) keeps the obstruction directions; [shared carrier versus residue orbit](https://github.com/eliottcassidy2000/translations/commit/ba08489c1258989be6a93a3d846d343c4c8eead0) separates the common underlying construction from the varying orbit. The [multiplier numeral entry](https://github.com/eliottcassidy2000/numerology/commit/da87efc0162e2acb2cda2a1a1f416df8ca293f4b) is only a numerical sighting.

[Companion replay](../04-computation/roth_root_gate_second_frobenius_degree_frontier_20261215.js).
