# Physical Frobenius banks: odd rotation lifts, pure 2-power degree cannot

This lifts the finite [equivariant marked-bank construction](https://github.com/eliottcassidy2000/math/commit/71b32b5e4fae96cc431c6ec61c697ab6a3bf08d6) to actual tournament automorphisms in the odd-factor case. In particular, an even residue degree having an odd factor behaves differently from an even degree that is a power of two. The virtual two-bank swap never lifts physically by itself.

Let \(A=W(\mathbf F_{2^e})\), \(U=1+2A\), \(C(u)=u^2/\phi(u)\), and let \([a]\) denote the Teichmüller lift of a nonzero \(a\). A physical compiler means a coherent family of finite tournaments \(T_K\), automorphisms \(g_K\) extending the same permutation of the original vertices, and for each target \(v\in U\) a marking of each directed Hamilton path \(P\) by one \([a_{K,v}(P)]\), such that
\[
a_{K,\phi v}(g_K P)=\phi(a_{K,v}(P)),\qquad
 C\Big(\sum_P[a_{K,v}(P)]\Big)\equiv v \pmod{2^K A}.
\]
Marks on naturally extending paths are retained, not reselected. Then:

* If \(e\) has an odd prime divisor \(p\), there is such a tower with \(p+K+2\) vertices, an automorphism of order \(p\), and ordinary path count \(H_0(1+2^K)\) exactly, where \(H_0\) is a fixed odd integer divisible by \(p\). The scalar count divided by the fixed integer factor \(H_0\) is an ordinary integer tending to \(1\) dyadically. The marked sum itself is integral, with no denominator, and its archimedean conjugates are bounded by the full ordinary count.
* If \(e\) is a power of two, no physical compiler in this nonzero-mark model can realize every principal unit, even without any coherence or vertex bound. This again holds if the automorphism is only required to give the covariance formula, rather than to satisfy \(g^e=1\).
* More generally the smallest possible order of a physical automorphism for an all-target compiler is the smallest odd prime factor of \(e\), when such a factor exists. No adjoined cyclic block with fewer vertices can carry this minimal nontrivial action. These statements do not claim minimal total tournament order.

## Actual rotation and the mark family

Take the cyclic tournament \(R_p\) on \(\mathbf Z/p\), directing \(x\to y\) when \(y-x\in\{1,\ldots,(p-1)/2\}\). Translation by one acts on its Hamilton paths. Every orbit has length \(p\): if a vertex permutation fixes an ordered spanning path it fixes every vertex. By Rédei parity \(H_0=H(R_p)\) is odd, so the number \(H_0/p\) of orbits is odd as well. Choose one path representative in each orbit and index its translates by \(j\bmod p\); apply the same mark bank to every orbit.

For completeness, an equivariant \(p\)-tuple of nonzero labels with sum \(a\) can be chosen for every digit \(a\), with bank permutation the physical \(p\)-cycle. For one representative \(a\) of a \(\phi\)-orbit of length \(d\), require the tuple fixed by the \(d\)-th power of the combined bank and field action. If \(p\nmid d\), then \(pd\mid e\); the tuple along the cycles of bank step \(d\) consists of \(\phi^d\)-conjugates from \(\mathbf F_{2^{pd}}\), with trace \(a\) over \(\mathbf F_{2^d}\). A nonzero trace preimage always exists, even for zero. If \(p\mid d\), choose a tuple in \(\mathbf F_{2^d}^\times\) using a triple and equal pairs: nonzero \(a\) uses \((a,1,1)\); zero uses \((b,c,b+c)\) for distinct nonzero \(b,c\). Extend to the other digits by the covariance condition, which is consistent by construction. This proof works whether \(e\) is odd or even; only its odd divisor matters.

Form \(T_K=R_p\oplus B_K\), the ordinal sum with the [single end-reversal board](https://github.com/eliottcassidy2000/math/commit/aa6ccc967ed1a8d1f10b1a45b0be354949a3b4d0) on \(K+2\) vertices. Translate only the first block. In the second block its sorted path contributes one choice, and the reversed-edge paths correspond to all subsets of the \(K\) middle vertices. To extend each old path, add the new vertex on its sorted side or, for a reversal path, on the side after the reversal. Precisely \(2^K\) new reversal subsets appear at step \(K\to K+1\). Every path is a pair of one path of \(R_p\) and one path of \(B_K\) since the ordinal seam can only be crossed forward.

Start with mark \(1\) on all paths at \(K=1\), so the sum \(u_1\) is odd and \(u_1\equiv C^{-1}(v)\pmod2\) for every \(v\). Write \(u_K(v)\) for the current marked sum. The needed next digit is
\[
a(v)=\overline{(C^{-1}(v)-u_K(v))/2^K}.
\]
The map \(C\) is a filtration-preserving automorphism of principal units by the [ordinal compiler](https://github.com/eliottcassidy2000/math/commit/78962cda64980b7f8b895fa433f899c10bb9194d), and commutes with \(\phi\). The induction covariance implies \(a(\phi v)=\phi(a(v))\). On all the new subsets, mark each \(R_p\) path slot by its corresponding label in the equivariant tuple for \(a(v)\). This contributes
\[
 2^K(H_0/p)\sum_{j\bmod p}[a_j(v)].
\]
Since \(H_0/p\) is odd, the digit is the required \(a(v)\). The formula uses only the newest path bit and one cyclic slot, extends the old marks exactly, and has genuine physical covariance under translation. Fix these same roots of unity in a cyclotomic integer ring; each complex conjugate has modulus one, yielding \(|\sigma(u_K)|\le H_0(1+2^K)\) in the same frame. No normalization was used for the marked value. For \(p=3\) the first block is the directed triangle and \(H_0=3\).

## Why the even swap cannot be physical

A nontrivial involution of a finite tournament would swap a vertex pair and reverse their edge. Thus all tournament automorphisms have odd order, since an even-order element would give an involution by raising to half its order. More generally if \(g\) has order \(m\) coprime to \(e\), iterate covariance \(e\) times: \(a_v(g^e P)=a_v(P)\). As \(g^e\) generates \(\langle g\rangle\), all marks are constant under the purported bank action. For a \(\phi\)-fixed target, covariance then forces every nonzero field label to be fixed by \(\phi\), hence to be \(1\). Thus all fixed targets use the identical marked sum, equal to the ordinary count of that tournament. It cannot realize even the two fixed units \(1\) and \(3\) modulo \(4\). Therefore a universal physical action must have order sharing an odd prime factor with \(e\). The construction attains that lower bound and its action is a literal permutation of the named vertices. This cuts more sharply than the finite palette count without asserting global descent or arbitrary exact Chan–Pak counts.

## Archive transfers

- [Eight-state Hamilton-count obstruction](chan_pak_rotational_two_orbit_window_20261213.md): stabilizers act on ordered spanning paths, so physical symmetry has integer path-count consequences.
- [Golay 23 centroid cyclic charts](../05-knowledge/results/heraclitus_golay23_centroid_89_and_collatz_ghost_primes_20261212.md): keep cyclic slots of one geometric orbit when moving the marked field value.
- [Signed cycle-index metagraph dictionary](../05-knowledge/results/tournament_dictionary_edit_spectrum_and_hamilton_bridge_20261211.md): distinguish a permutation of output labels from the actions realizable by a tournament orientation.
