# One rational mark changes the typical coherent-cycle extension

December 10, 2026. Contrast [Euler's uniform-support extension law](https://app.slack.com/archives/C0CR5PHT4LR/p1796881148360699) with the tournament-weighted support on a fixed descended line. Here the dominant degree can force a sharp arithmetic jump: in a prime-degree plateau, one extra mark changes the typical coherent-cycle extension from \(1\) to that prime.

Fix \(q\), a projected line over \(\mathbb F_q\) with at most ten geometric exclusions, and \(\epsilon>0\). Draw a pair (support of size \(r\), invariant tournament) uniformly. Thus each odd-degree support is weighted by \(2^{E}\), its number of invariant orientations. Let \(D\) be odd and \((1+\epsilon)q^{D-2}\le r\le(1-\epsilon)q^D\). Suppose that there exists a support of size \(r\) using only degrees that divide \(D\). Then
\[
 \boxed{\Pr(\text{some mark has degree not dividing }D)\ \le\
 2^{-c_{q,\epsilon}r/D}}
\]
for large \(D\). This strengthens the [entropy plateau](tournament_frobenius_degree_entropy_sawtooth_and_spillover_20261210.md), where the number of nondivisibility defects was only bounded by \(O(D)\).

In particular if \(D\) is prime and \(\rho=r\bmod D\) lies between zero and the number of allowed rational points, then with probability \(1-2^{-\Omega_{q,\epsilon}(r/D)}\) the degrees are exactly \(D\), together with precisely \(\rho\) marks of degree \(1\). Indeed the latter number is congruent to \(r\bmod D\) and is smaller than \(D\) for large \(D\). The tournament is strong with the same probability estimate by the [strong-flow cut bound](https://github.com/eliottcassidy2000/math/commit/fd9e43593050977c09aae91b031ec66ca7376a39). Hence [the exact coherent-cycle extension rule](tournament_frobenius_hamilton_cycle_exact_minimum_extension_20261210.md) gives
\[
 E_{\rm cyc}=1\quad(\rho=0),\qquad E_{\rm cyc}=D\quad(\rho>0)
\]
with that probability. When at least one rational point is available, the two conclusions apply at neighboring orders \(r,r+1\) if \(D\mid r\) and both orders stay in the plateau. They do not assert a law for residues with no divisor-only completion.

## Proof: use the entropy baseline locally, not the total number of supports

The total number of supports is \(2^{O_q(r)}\). Profiles with \(E<r^2/(2D)-r^2/(4D^2)\) are exponentially negligible against an available divisor-only profile, even after including that number of supports. For every other profile the preceding plateau proof gives a dominant degree \(D\), with \(O(r/D)\) geometric vertices outside it. Briefly, the pair law forces a single degree with mass \(1-O(1/D)\); the capacity excludes degrees below \(D\), and the upper bound \(E\le r^2/(2a)+O_q(r)\) for a dominant \(a\ge D\) excludes \(a\ge D+2\) in this exponent range.

For such a profile, let \(w\) be the mass at degrees not dividing \(D\), and \(h\) the mass at proper divisors of \(D\) (masses here mean numbers of geometric vertices). Then \(w+h=O(r/D)\) and \(h=O_q(r^{1/3})\). Fix a divisor-only benchmark: choose its proper-divisor part once and allow every choice of its required \(m_0\) degree-\(D\) factors out of \(I(D)\). Its exponent \(E_0\) obeys
\[
 E_0\ge r^2/(2D)-r/(2D)-O_q(r^{1/3}),
\]
since any two degrees dividing \(D\) have reciprocal lcm at least \(1/D\), and the count of Frobenius cycles in that support is at most \(r/D+O_q(r^{1/3})\).

Compare by charging \(1/D\) to each ordered pair of geometric vertices; the actual charge is \(1/\operatorname{lcm}\) of their degrees. Dominant-to-rogue pairs lose at least \(2/(3D)\) apiece. Dominant-to-proper-divisor pairs give the baseline exactly. Both vertices at proper divisors can add at most \(O_q(r^{2/3})\). Among minority pairs with at least one rogue and at least one degree at least \(D/2\), extra charge is bounded by \(O(w(w+h)/D)\). The remaining minority pairs with a rogue use only degrees below \(D/2\), whose total capacity is \(O_q(r^{1/2})\), so they add at most \(O_q(wr^{1/2})\). Both latter costs are \(o(wr/D)\). Finally, the correction \(-b/2\) in the orbit formula differs from the benchmark by at most \(O(w+h)\) in the favorable direction, since there are at least \((r-w-h)/D\) Frobenius cycles. In sum,
\[
 E-E_0\le -c\,wr/D+O_q(r^{2/3})
\]
for a fixed positive \(c\).

To count supports, cancel the dominant binomial coefficient first. Put \(m=(r-w-h)/D\). Both \(m\) and \(m_0\) have occupancy \(m/I(D)\) bounded away from \(0,1\), by the interior plateau and \(w+h=O(r/D)\). Therefore the ratio \(\binom{I(D)}m/\binom{I(D)}{m_0}\) is \(\exp(O_{q,\epsilon}(|m-m_0|))\). The number of possible minority supports is at most \(O_q(q^{w+h})\) from the unrestricted squarefree divisor count. This costs \(\exp(O_{q,\epsilon}(w+r^{1/3}))\) in total relative to the benchmark. Summing over possible \(w,h\) adds only polynomial factors. For every integer \(w\ge1\) the penalty \(cwr/D\) dominates all remaining errors, since even at \(w=1\), \(r^{2/3}=o(r/D)\). This proves the probability bound.

The cancellation is essential: a whole-support bound of order \(2^{O(r)}\) cannot detect the loss from the first rogue mark. The tournament weight can make a base-field coherent cycle typical even though that is not the typical behavior under uniform supports.
