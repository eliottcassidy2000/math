# Arbitrary unramified odd-prime probes on mixed conductor boards

This extends [Fermat's pinned Frobenius at 2](https://github.com/eliottcassidy2000/math/commit/7696cd2af5c1efe75d30b121aca065a8c30adcb9) and [Parmenides's odd-prime conductor independence](https://app.slack.com/archives/C0CR5PHT4LR/p1796930855405859). Fix a prime \(p\), positive depths \(a_i\) which may differ, and finitely many **odd** test primes \(S\), fixed in advance (they may include \(p\) when \(p\) is odd). Choose the varied conductor primes \(\ell_i\) outside \(S\), with \(v_p(\ell_i-1)=a_i\), and surjective conductor characters \(\chi_i\) of orders \(p^{a_i}\).

Any feasible directed conductor board \(x_{ji}=\chi_j(\ell_i)\) and any feasible values at 2 can be realized with **all** the additional readings
\[
 \chi_i(s)\in\mathbb Z/p^{a_i},\qquad s\in S,
\]
prescribed independently and arbitrarily. At odd \(p\) the directed board and the reading at 2 are unrestricted, even at mixed depths. At \(p=2\) the only restrictions are the established binary reciprocity for the conductor board and the depth-dependent parity at 2. Consequently, after pushing independent conductor generators to spanning inertia labels of a target abelian \(p\)-group, the target Frobenius at every \(s\in S\) can be set independently to any target group element. This is arithmetic realizability, not an analytic Habiro comparison.

## The extra radicals do not add an overlap

In the induction at a new conductor of depth \(a\), put \(m=p^a\), \(K=\mathbb Q(\mu_m)\), \(K'=\mathbb Q(\mu_{pm})\). Let \(B\) be the compositum of \(K'\) and the old conductor fields. Over \(K\) use the Kummer field
\[
 L=K\big(2^{1/m},\,\ell_j^{1/m}\ (j\ \text{old}),\, s^{1/m}\ (s\in S)\big).
\]
The odd-prime radicals here are independent in the required Kummer groups: valuation at a prime of \(K\) above any one of the marked odd primes reads its exponent, since it is unramified in \(K/\mathbb Q\) when it differs from \(p\). The \(2\)-coordinate is as in the original argument and is independent of those odd coordinates. At odd \(p\), valuation at 2 also proves independence. If \(p\) itself is an additional test point, all other valuations first remove their coordinates, and \(p\) has exact order \(p^a\) as a Kummer class over \(K\). Indeed losing even one layer would put a \(p\)-th root of \(p\) in \(K\) after multiplying the putative root by a \(p^a\)-th root of unity. This contradicts the non-Galois pure degree-\(p\) field \(\mathbb Q(p^{1/p})\) being a subfield of an abelian extension. Thus the test at \(p\) is free as well.

For odd \(p\), complex conjugation fixes the chosen real radicals and acts by inversion on the Kummer group; its commutators exhaust that group since 2 is invertible. The maximal abelian subfield of \(L/\mathbb Q\) is therefore \(K\), so \(L\cap B=K\). This proof does not require the old depths to equal the new depth.

For \(p=2\), complex conjugation similarly kills squares of the Kummer group in its abelianization. The original calculation of the maximal abelian subfield is unchanged except for adjoining the square roots of the additional odd \(s\)'s: at \(a=1\) the \(2\)-radical contributes \(\sqrt2\) to \(L\), not to \(B\); at \(a=2\) it contributes the \(\sqrt2\) already in \(K'\); at \(a\ge3\) the possible further abelian contribution would be a fourth root of 2, impossible in an abelian extension of \(\mathbb Q\). For the newly adjoined odd square roots, any product involving a nonempty subset of \(S\) is ramified at a prime in that subset, whereas \(B\) is unramified at all of \(S\). This also holds after multiplying by square classes from the old overlap: those are unramified at \(S\). Hence *none* of the new square-root directions enlarges \(L\cap B\). No parity restriction on the additional readings is created.

Use [Chebotarev](https://jmilne.org/math/CourseNotes/CFT.pdf#page=173) in \(LB\). The automorphism on \(B\) imposes the old characters at the new conductor and its exact depth through \(K'\). The automorphism on \(L\) specifies the new character's values at the old conductors and at \(2,S\). The overlap check just given recovers exactly the prior constraints and leaves the \(S\) readings free. A chosen prime above the new rational prime fixes the normalization of its power-residue character. Avoid the finite set of old and test primes and continue the induction.

For example with \(p=2,\ a=2,\ S=\{3,5\}\), the conductor 13 realizes the prescribed readings \(\chi(2)=1,\ \chi(3)=0,\ \chi(5)=1\): the cubes of 2, 3 and 5 mod 13 are \(8,1,8\), and 8 generates the fourth roots of unity there.
