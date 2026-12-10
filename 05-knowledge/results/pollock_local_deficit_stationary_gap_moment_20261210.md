# The Pollock local/real deficit is a bounded-gap moment

**Proved.** In the balanced same-index-total sieve, the entire initial deficit of local/real admissible scalar targets has an \(M^{5/3}\) leading term given by a finite moment of successive local shell gaps. This puts the [adjacent](cauchy_pollock_adjacent_shell_overlap_20261210.md) and [three-shell](pollock_three_shell_correction_20261210.md) corrections in one formula: the right coefficient is the probability of two endpoint successes **with no intermediate success**. The finite gap bound makes the correction saturate. This statement does not count integer representations or compare different index totals.

## 1. A stationary, uniformly bounded shell-gap process

Fix integer \(M>0\) and let \((a,b)\) be Haar uniform in \(\widehat{\mathbf Z}^2\). Let \(I\) be the product of the local joint images for the moment coordinates. Set
\[
 X_j={\bf1}_{I}(a+j,b-jM), \qquad
 \kappa_d(M)=\Pr(X_0=X_d=1,\ X_1=\cdots=X_{d-1}=0),\quad d\ge1.
\]
Translation is Haar-preserving, so the binary process is stationary. The [uniform core-progression theorem](cauchy_pollock_uniform_gap_same_shell_local_sieve_20261210.md) gives a hit in any \(G=1368\) consecutive slots for all integer \(a,b\), by applying it to the fixed line with \(n=Ma+b\). This also holds on the whole profinite pair space: the joint images are closed (they are continuous images of compact local lattices), and a finite union of their translates covering every integer pair covers the closure. Thus \(\kappa_d=0\) for \(d>G\).

If \(\delta=\Pr(X_0=1)\), then
\[
                    \sum_{d=1}^G\kappa_d=\delta,\qquad
                    \sum_{d=1}^G d\kappa_d=1.                         \tag{1}
\]
The first partitions hits according to their next hit. For the second, every time belongs to exactly one half-open interval from a hit up to its next hit. A length-\(d\) gap can place time zero at each of its \(d\) positions; stationarity gives the same probability \(\kappa_d\) for each. No mixing of the shell process is assumed. In particular \(\kappa_1=\rho_{01}\) and \(\kappa_2=\rho_{02}-\rho_{012}\), the already [computed periodic factors](pollock_distance_two_dyadic_complete_20261210.md).

## 2. Count consecutive successes rather than arbitrary intersections

Let \(w(u)=u^{3/2}/\sqrt{10}\), \(R\asymp M^{2/3}\) with fixed upper and lower constants, and put
\[
 I_d(R)=\int_0^R(2w(u)-dM)_+\,du .
\]
If \(C(M,R)\) counts the excess targets \(0\le n\le MR\) that have a real and local witness at a common integer label, then
\[
 C(M,R)=\delta\int_0^R 2w(u)\,du
          -\sum_{d=1}^G\kappa_d(M) I_d(R)
          +O(R^{5/2-1/72}).                                           \tag{2}
\]
The error constant may depend on the fixed scale bounds and \(G\), not on \(M\).

Indeed the upper and lower ends of \([MA-w(A),MA+w(A)]\) are increasing throughout the relevant range for large \(M\). Thus all labels between two real hits are real hits as well. For a given scalar with \(k>0\) real/local hits, its indicator is \(k-(k-1)\), where the subtracted \(k-1\) are pairs of *consecutive* hits. On a geometric overlap at separation \(d\), consecutivity is therefore precisely the profinite event defining \(\kappa_d\); no label outside the two endpoints needs testing. The exact interval overlap differs from \(2w(A)-dM\) by \(O_G(\sqrt R)\) in length before positive part, and summing gives \(O_G(R^{3/2})\). The finitely many labels near \(R\) cut off by the contiguous window contribute \(O(M)\): real nonnegative witnesses force \(A\le3R/2\), and the monotone lower endpoint excludes \(A>R+O(1)\) at the fixed scale. In the counted range the nonnegative-index side condition is automatic for large \(M\).

The original [finite local brackets](cauchy_pollock_adjacent_shell_overlap_20261210.md) approximate every translated membership test at the chosen depth. An event formed by at most \(G+1\) such labels and their complements is unchanged unless some membership is uncertain, so the bracket loss is at most \(G+1\) times the single-label loss uniformly in \(M\). Use the same CRT modulus and monotone-area lattice discrepancy as in the two-label proof. This proves (2), with a fixed number of terms even when many real intervals overlap.

## 3. Saturation and the deficit constant

Using (1), the main term derivative in \(R\) is
\[
                 M\sum_{d=1}^G \kappa_d(M)\min(d,2w(R)/M).
\]
Once \(2w(R)\ge GM\) this derivative is exactly \(M\). In particular for any fixed scale \(R\asymp M^{2/3}\) beyond that threshold,
\[
 MR-C(M,R)
   =\frac35\left(\frac{\sqrt{10}}2\right)^{2/3}
        M^{5/3}\sum_{d=1}^G d^{5/3}\kappa_d(M)
           +O(R^{5/2-1/72}).                                         \tag{3}
\]
To compute the constant for a gap \(d\), integrate its shortfall \(dM-2w(u)\) up to \(R_d=(dM\sqrt{10}/2)^{2/3}\), obtaining \(3dM R_d/5\). There are no subsequent same-shell local/real misses up to the larger real-window upper limit in the uniform-gap theorem, provided one chooses the boundary scale slightly beyond \(R_G\).

Even without enumerating the long gaps, the constant has sharp moment constraints. Jensen gives \(\sum d^{5/3}\kappa_d\ge \delta^{-2/3}\), while the length-biased law in (1) gives the upper bound \(G^{2/3}\). Inserting the already explicit \(\kappa_1,\kappa_2\) into Jensen strengthens the lower bound to
\[
   \kappa_1+2^{5/3}\kappa_2+
   \frac{(1-\kappa_1-2\kappa_2)^{5/3}}
        {(\delta-\kappa_1-\kappa_2)^{2/3}}.
\]
This is the exact gap-moment carrier for extending the first two overlap windows, rather than extrapolating their pair densities into the many-shell regime.
