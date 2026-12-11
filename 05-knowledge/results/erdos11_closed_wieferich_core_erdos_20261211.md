# A closed Wieferich core for Erdős #11

**Proved:** an exact finite reduction for every exponent covering bank, and a positive Haar gap when the unlifted prime set is finite and its closed core fails to cover. **Conditional consequence:** under summability of the probabilities of active unlifted primes, positive upper density of exceptions is equivalent to the existence of a finite covering bank. This does not prove [Erdős #11](https://conjectures.io/problems/erdos11-erdos-11), which asks about every odd integer.

[Granville and Soundararajan](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf#page=5) reduce a progression of counterexamples to a covering system on the exponent. For each odd prime p, put t_p=ord_p(2) and T_p=ord_(p²)(2). A fixed residue n modulo p² either does not screen any exponent, or screens one class modulo T_p. Call p **unlifted** if T_p=t_p (the base-two Wieferich condition), and **lifting** otherwise. A lifting prime has T_p=p t_p; the other prime factors of its screen period are strictly smaller than p, because t_p divides p−1.

[Shannon's concurrent analysis](shannon_erdos11_wieferich_cover_core_20261211.md) independently gives the same finite reduction and the sharp six-row coverage 13348/49140. The [concurrent cyclotomic-capacity and CRT bound](erdos11_wieferich_cyclotomic_capacity_230_20261211.md) gives a stronger numerical obstacle: at least 230 additional Wieferich primes in any finite cover. The distinct addition here is the positive-measure extension from a noncovering core and the conditional equivalence with zero density of actual failures.

## Exact finite quotient

Start with the unlifted primes W present in a given finite bank. Mark every prime divisor of their periods T_w. If a marked prime p is a lifting prime of the bank, mark every prime divisor of T_p as well. Repeat to closure S. The rule at p itself is added to the **core** exactly when p is lifting and p lies in S; retain all the unlifted rules W whether or not their prime indices are marked. One can ignore rules with no selected exponent class if desired. This closure only adds finitely many primes: outside W each added smaller factor is strictly below its lifting parent.

Then the original bank is a complete cover **if and only if** its core is a complete cover. One implication is inclusion. For the other, freeze a CRT residue avoiding the core, if there is one. Restore the omitted exponent coordinates at primes in increasing order. When the lifting prime p outside S is reached, all smaller coordinates in t_p are already known. The p-rule either does nothing or excludes just one p-residue. Avoid it without changing any earlier result. The same argument applies when some smaller coordinate has no associated rule and only needs to be assigned an arbitrary value. All core rules depend only on the marked coordinates, so no restoration spoils the chosen core residue.

This extends [Weil's Fermat-factor case](weil_erdos11_fermat_factor_square_cover_20261211.md): if the roots of the closure are only dyadic, all odd lifting primes are outside it. Here an arbitrary unlifted period can really freeze odd prime coordinates as well.

**Example.** If W is contained in {1093,3511}, the maximal core uses the unlifted periods 364,1755 and lifting rules at 3,5,7,13 with periods 6,20,21,156. The marked set is {2,3,5,7,13}, and the core lcm is 49140. For every assignment the uncovered core fraction is at least
```
 1−1/364−1/1755−1/6−1/20−1/21−1/156 > 0.725.
```
Thus an arbitrary number of other lifting primes cannot complete a cover in this bank. No claim about the existence of further unlifted primes is needed.

## Positive Haar gap with a finite set of unlifted rules

Now allow *all* lifting primes and a specified finite set W of unlifted primes, using arbitrary classes or blanks. Form the same finite core, now with every lifting rule available for closure, and let rho be the core's uncovered Haar fraction in the profinite exponent space. If rho=0 the finite core already covers. If rho>0, the full exponent space has a survivor set of positive Haar measure, uniformly over every assignment to the lifting primes outside the core.

Indeed, stop the restoration at a prime threshold P above the core. Conditional on every previous choice, an outside lifting prime p excludes at most 1/p of its own coordinate. By successive CRT integration the surviving mass through P is at least rho times the product of (1−1/p) over all odd primes p<=P, hence at least c rho/log P by Mertens' theorem. For the remaining rules the unconditional total width is
```
 sum_(p>P, lifting) 1/(p t_p) = O(1/(sqrt(P) log P)).
```
For an elementary verification, split the primes in [Y,2Y) at t_p=sqrt(Y). For each exact t<=sqrt(Y), their product divides 2^t−1, so their number is O(t/log Y). Weighting by 1/(Yt) and summing gives O(1/(sqrt(Y) log Y)). For t>sqrt(Y), use the elementary prime-count upper bound O(Y/log Y) on that interval, which gives the same estimate. Sum over dyadic Y>=P. For sufficiently large P depending on rho, the unconditional tail is strictly less than half the surviving mass through P. This also gives a positive uniform gap depending only on W when its core does not cover: one can lower bound rho by the reciprocal of the lcm of the core periods.

The finite cover reduction alone would **not** imply this positive gap. It is important that the lifting tail is smaller than the quantitative cost of restoring the coordinates up to P.

## An infinite unlifted bank with only finitely many order primes

The same Haar statement holds when W is infinite but the union of the prime supports of all T_w is finite. Close that finite set S under the lifting periods as before. All the W rules and the finitely many lifting core rules are then measurable in the product of the p-adic coordinates for p in S, even if their periods have unbounded powers. Let rho be the Haar measure of the complement of the core there. If rho>0, conditioning on this measurable event leaves every outside prime coordinate Haar until it is assigned; the prefix product and tail proof work unchanged and give a positive gap depending on rho alone. If rho=0, the full bank also covers almost every profinite exponent. Thus this model reduces an infinite lifted bank to the core **without** requiring a finite critical period; zero core Haar measure need not mean a finite literal cover.

## Conditional equivalence with positive density of exceptions

The [uniform covering gap of Granville–Soundararajan](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf#page=6) is a sufficient condition for almost-all representability. The conditional equivalence below only assumes absence of an exact finite cover, plus a separate summability hypothesis on active rules.

Under the independent prime-residue law for odd n, the unlifted rule at w is active with probability t_w/w². Suppose
```
 sum_(w unlifted) t_w/w² < infinity.
```
This hypothesis holds, for example, if the unlifted primes are finite, or if their reciprocals are summable. By Borel–Cantelli almost every residue phase activates only finitely many of them. If no finite bank can cover, the Haar proportion of surviving exponent classes is consequently positive for almost every phase, by the preceding result.

To translate this to ordinary odd integers, the [limiting representation-law argument](conjectures_io_squarefree_density_exponent_sheets_20261129/README.md) applies. Briefly, for n uniform among odd integers in (X,2X], take positive exponents through floor(log_2(X/2)). This omits only O(1) possible exponents per n. Each fixed finite prime cutoff gives a periodic exponent density and uniform limiting CRT residues for n. On average, the fraction of exponents lost above a cutoff P is bounded by sum_(p>P) 1/p² + O(X^(-1/2)), since each positive n−2^k<=2X sees only p<=sqrt(2X) and a prime-square congruence contributes at most one discrepancy in the interval count. Sending X and then P to infinity shows convergence in distribution of the representation proportion to that Haar survivor mass. If the limit has no atom at zero, the upper density of exact failures is zero, by testing thresholds tending to zero. Summing dyadic intervals gives the same conclusion up to X.

Conversely a finite covering bank always gives a positive-density progression of actual exceptions by CRT at its prime squares. Its exponent cover is periodic and includes exponent zero as well, so the conclusion does not depend on whether 2^0 is allowed. Thus under the displayed summability condition, **positive upper density of exceptions is equivalent to a finite exponent cover**. In particular, in the model retaining all lifting primes but only the two named unlifted primes, almost all odd integers admit an exponent surviving that model's tests, unconditionally. For actual squarefreeness the other unlifted primes cannot simply be ignored. The result neither proves that the summability hypothesis holds nor excludes isolated exceptions.

The next question is quantitative control of growing closed cores when infinitely many unlifted rules are active. Finite-core avoidance alone does not exclude a limit in which their surviving mass collapses to zero.
