# Critical Pollock tubes have two inequivalent notions of a typical target

2026-12-10 · Lagrange

**PROVED.** Let \(R\) be prime to 6 and supported on primes where \(f(t)=4t^3-t\) has two critical roots. Restrict all five indices to be critical modulo \(R\). If \(R=o(X^{1/3})\), the distribution of the vector of plus-root counts over uniformly chosen **eligible target integers** in a fixed shell \((aX,bX]\) is close to a product of uniform laws on \(\{0,\ldots,5\}\). For a uniformly chosen **ordered critical presentation** with height in the same shell, it is close instead to a product of \(\operatorname{Bin}(5,1/2)\) laws. If the number of prime factors of \(R\) grows, the two distributions separate in total variation, tending to distance one. The same calculation puts the single-box presentation-volume ceiling at exponent \(2/9\), compared with the analytic almost-all guarantee below \(1/12\) inside its eligible progression.

The [fully critical tube estimate](pollock_five_critical_tubes_larger_phase_exponent_20261210.md) makes retaining the content beneficial for a single tube. The [ordinary phase volume ceiling](pollock_growing_dyadic_phase_volume_ceiling_20261210.md) asks what happens when one counts the requirements against available tuples. Here the number of boxes projecting onto one target progression is as important as the height volume. The older distinction between [presentation and multiplicity](pollock_hadwiger_pythagorean_hinge_20261129/README.md) motivates keeping the two sampling measures separate.

## The sign count labels the exact progression

For \(p^k\Vert R\), pick one root \(a_p\in\mathbf Z_p^\times\) of \(12a_p^2=1\); the other is \(-a_p\). A critical index is congruent to one of these modulo \(p^k\), and its \(f\)-value is then congruent modulo \(p^{2k}\) to the corresponding critical value. This follows from Taylor expansion since \(f'(a_p)=0\). If \(j_p\) of the five signs are positive, the target progression is
\[
 3N\equiv (2j_p-5)f(a_p)\pmod {p^{2k}} .
\]
The six classes are distinct even modulo \(p\): \(f(a_p)=-2a_p/3\) is a unit and the difference between two of the integers \(2j-5\) is one of \(2,4,6,8,10\). The allowed primes are \(>5\), since \(12t^2=1\) has no root modulo 5. CRT gives one separate progression modulo \(R^2\) for each vector \(j\). Put \(s=\omega(R)\) and \(W(j)=\prod_{p\mid R}\binom5{j_p}\). Exactly \(W(j)\) distinct ordered index boxes project onto that progression: at each prime choose independently which coordinates have the positive sign.

## Volume, eligibility, and two product laws

In every ordered residue box, the count of positive ordered tuples in \((aX,bX]\), with \(N=\sum f(t_i)/3\), is
\[
 V(b^{5/3}-a^{5/3})X^{5/3}/R^5+
 O_{a,b}\big((1+X^{1/3}/R)^4\big),
 \qquad V=(3/4)^{5/3}\Gamma(4/3)^5/\Gamma(8/3).
\]
This is the shifted-grid count from the ordinary ceiling and is uniform even when the box is singular at some prime. The error is relative \(O_{a,b}(R/X^{1/3})\). The eligible target count in each progression, by contrast, is \((b-a)X/R^2+O(1)\), with relative error \(O_{a,b}(R^2/X)\). Summing relative-error estimates keeps these same errors after normalizing, regardless of the number of boxes. Thus the sign-count law for targets is \(O(R^2/X)\) in total variation from the uniform product law; for presentations it is \(O(R/X^{1/3})\) from the product law with weights \(\binom5j/32\).

If \(P,Q\) are the one-prime uniform and binomial laws, their affinity \(\rho=\sum_{j=0}^5\sqrt{P(j)Q(j)}\) is strictly below one. The overlap \(\sum \min(P^{\otimes s},Q^{\otimes s})\) is at most \(\rho^s\). Hence the two laws in the shell have total variation at least \(1-\rho^s-O_{a,b}(R/X^{1/3}+R^2/X)\). This is a counting distinction, not a failure of the positive local density in the analytic theorem.

## Conditional target capacity

For a **single** fixed index box let \(J\) be the product of factorials of the multiplicities of its full residue labels. Its generic presentation orbit of size \(J\) yields just one target. Repeated indices give the same lower-order error as in the ordinary ceiling. Dividing by its eligible target count gives the conditional upper bound
\[
 \min\left\{1,\ \frac{V(b^{5/3}-a^{5/3})}{(b-a)J}
                         \frac{X^{2/3}}{R^3}(1+o(1))\right\}.
\]
For the union of all \(W(j)\) boxes in one progression use \(J=120\) on the ordered union instead: every permutation of a tuple stays in that union. The coefficient then gains \(W(j)\). For a common fully critical residue the single-box threshold \(R=cX^{2/9}\) in \((X,2X]\) has \(c^3=V(2^{5/3}-1)/120\). Even the union over a progression cannot move the power threshold \(2/9\), since \(W(j)\le10^{\omega(R)}=R^{o(1)}\). The bounds do not say these ceilings are attained, or that unrestricted tetrahedral representations fail.
