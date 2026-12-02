# Fourier tests for contacts that must leave their proposed Moore addresses

The [moving-address Gram test](../moore57_moving_address_gram_20261202/README.md) treated all address vectors together. Here we separate them into single-character tests. The bounds below apply to a putative exact degree-57 diameter-two Moore graph, not merely to a regular cover. The proposed labels need not be respected by the actual graph. We use the [same rooted Moore equations](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf).

## One balanced bit: at least 394 disagreements

In each of the 57 branches, mark 28 sites \(+\) and 28 sites \(-\). For each unordered branch strip independently propose that the matching preserves or reverses that bit. Count physical contacts that disagree, once per contact.

Let \(U\) have one column per branch, the unit vector given by its marked signs divided by \(\sqrt{56}\), and let \(X=U^*BU\) for the leaf adjacency \(B\). Its diagonal vanishes. Because every column is centered on its own branch, the exact leakage matrix \(D=(I-UU^*)BU\) satisfies
\[
D^*D=56I-X-X^2.
\]
Thus \(X\) has 57 eigenvalues in \([-8,7]\) with sum zero. After shifting by eight their sum is \(456=30\cdot15+6\). At fixed sum the maximum of the sum of squares on \([0,15]^{57}\) is attained by 30 values equal to 15, one equal to 6, and the rest zero. It follows that \(\operatorname{tr}(D^*D)\ge54\). Equality would force exactly one interior eigenvalue and leakage of rank one.

Rank one is impossible. If \(D\ne0\), there is a strip between branches \(i,j\) in which the marked bits are neither entirely preserved nor entirely reversed. Both opposite residual blocks for this strip are nonzero: the two compressed entries are transposes and both edge operators are isometries. The diagonal residual blocks vanish. Restricting columns \(i,j\) to their two branches therefore proves they are independent. Consequently the leakage trace is strictly greater than 54. The two-column argument also works for complex unit vectors in place of signs.

Let \(e_{ij}\) count actual errors against the proposed sign on a strip. It is even because a mismatch in one half is balanced by a mismatch in the other. The squared-norm defect from the two ordered directions is
\[
 2\bigl[1-(1-2e_{ij}/56)^2\bigr]=8e_{ij}(56-e_{ij})/56^2 .
\]
For positive \(e_{ij}\) the coefficient of \(e_{ij}\) is at most \(8\cdot54/56^2\). The trace bound forces the total to exceed 392 and evenness makes it **at least 394**. This already applies to a nontranslation proposal whenever each proposed strip map respects one marked balanced split up to reversal.

## Aggregating over address characters

- **Eight XOR addresses.** Each of the seven nontrivial characters of \(\mathbb F_2^3\) defines one balanced bit, and any contact with a nonzero address discrepancy violates exactly four of them. Thus at least \(\lceil 7\cdot394/4\rceil=\mathbf{690}\) physical contacts disagree with the proposed translations, up from 509.
- **Quaternion or dihedral addresses.** Project \(Q_8\) or the dihedral group of order eight onto its central quotient \(C_2^2\). Apply the three balanced tests there. Every error across central cosets violates two of them, and an error within a coset violates none. At least \(\mathbf{591}\) contacts must cross the wrong coset. In fact it suffices that the proposal act by translations on this quotient, with completely arbitrary maps inside cosets. This isolates which layer of the [Cayley–Dickson model](../cayley_dickson_moore_tournament_third_carry_20261202/README.md) must break, rather than charging its inner sheet wiring.
- **Seven cyclic addresses.** Take the six nontrivial complex characters of \(\mathbb Z/7\); one column per branch is again centered with norm one, and the same trace lower bound applies in each compression. If a strip has discrepancy counts \(n_a\) and \(e=56-n_0\), its compressed entry in a character sector is, up to the unit phase of the proposed translation, \(\sum_a n_a\chi(a)/56\). Parseval over the seven characters makes the sum of all six leakage traces equal to the sum over strips of
\[
 14\left(1-\sum_a n_a^2/56^2\right).
\]
A positive \(e\) is at least two: an otherwise perfect address permutation cannot move a single contact out of one address and still balance all destinations. Also \(\sum_a n_a^2\ge(56-e)^2+e\), so the displayed contribution is at most \(14\cdot109\,e/56^2\). Against the lower bound \(6\cdot54\), this requires **666** errors, up from 490. The same Parseval argument for any eight-element abelian address group gives 680; for the binary group the separate sign and rank argument is stronger.

A search can impose each character's floor separately, instead of validating only the aggregate. This protects against a candidate piling all its permitted motion into the wrong channel. No bound here asserts that an unconstrained degree-57 graph does not exist or that the listed floors are attainable. The companion replay checks the balanced-sign Gram and strip defect on Hoffman–Singleton, and the integer arithmetic behind all the degree-57 bounds.
