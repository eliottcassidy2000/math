# Erdős 11, 23 and 51 through the square-sum graphs on [1,n]

November 29, 2026. Let \(Q_n\) have vertices \(1,\ldots,n\), with \(x\ne y\) adjacent iff \(x+y\) is square. The same labelled edge is an involution \(x\mapsto s-x\) for a square \(s\). The three applications distinguish the integer reflection, its residue quotient, and a different involution-like arithmetic replacement preserving a totient. They are not equivalences between the conjectures.

## 1. Erdős 11: fold the prime-square edge, but keep its sign

[Problem and overnight bound](../conjectures_io_overnight_index_20261129/README.md). At a prime-square label \(s=p^2\), the matching \(x\leftrightarrow s-x\) in the interval is the restriction of negation modulo \(p^2\). The Erdős 11 obstruction \(p^2\mid n-2^e\) says exactly that \(-n\) is the reflected partner of the point \(2^e\) along the modular doubling orbit. This is a residue model, not a claim that a squarefree difference can be recognized by an ordinary square-sum edge.

The labels \(9,25,49\) arrive in \(Q_5,Q_{13},Q_{25}\) respectively. No new label is added between \(Q_{25}\) and \(Q_{32}\): the maximal sum is 63 at order 32. On precisely these first three odd-prime-square moduli, the full unit size, doubling orbit size, and orbit size after passing to signs are:
  
| modulus | \(\varphi(p^2)\) | \(\operatorname{ord}_{p^2}(2)\) | order in units modulo \(\{\pm1\}\) |
|---:|---:|---:|---:|
| 9 | 6 | 6 | 3 |
| 25 | 20 | 20 | 10 |
| 49 | 42 | 21 | 21 |

For the first two moduli, the half-period gives \(-1\); for 49 the order is odd and negation exchanges the two disjoint doubling orbits of units. Folding the sign there makes every unit look reachable, though exactly half are actually reachable. More concretely, replacing a target by its negative toggles activation modulo 49 for every unit. At 9 and 25 it merely shifts the phase. This is a reason to store the sign in any modular exponent-cover search; the mod-49 graph cannot be modeled as just a clock on unsigned labels.

For any odd \(n\), the three square obstructions together leave at least **310 positions per 420 exponents**, a sharp count over choices of \(n\). With all three active the blocked class sizes are 70, 21 and 20. The latter two overlap once by coprimality, so the union is at most 110. Choose phases \(0,1,1\) modulo \(6,20,21\); the first class is disjoint from each of the last two by parity and mod 3 respectively. The compatible residues \(n\equiv1,2,2\) modulo \(9,25,49\) have the odd witness \(20827\). Inactive tests cannot increase the bound because any inactive test may be replaced in the model by an arbitrary class.

This still does not answer the exact integer problem: residues may be covered by other prime squares and the admissible exponents are at most \(\log_2 n\). In the short window through 32, the first odd target losing **both** \(2\) and \(4\) is \(29\):
\[
29-2=27,\quad29-4=25,\quad29-8=21 .
\]
The third difference survives. The two initial failures involve different prime squares, since the differences are 2 apart. The same pair of square divisibilities occurs on the odd progression \(29\bmod450\). This demonstrates locally what the overnight bound had to count globally: distinct prime contacts, not repeated uses of one obstructing modulus.

## 2. Erdős 23: the obstruction changes from a right-angle boundary to a triangle

[Overnight defective-pentagon bound](../conjectures_io_defective_pentagon_absorption_20261129/README.md). Three distinct edge labels \(a^2,b^2,c^2\) form a triangle exactly when the three half-signed sums
\[
\tfrac12(a^2+b^2-c^2),\quad \tfrac12(a^2+c^2-b^2),\quad \tfrac12(b^2+c^2-a^2)
\]
are distinct positive integers in range. Thus the roots must have even squared sum and, in increasing order, the largest squared root must be strictly below the sum of the other two squares. This is the acute side of the \(3,4,5\) boundary: \(9+16=25\) gives a forbidden zero vertex and the two positive vertices 9 and 16. The label 1 cannot be an edge between distinct positive integers. Among the remaining distinct labels at most 49 the only positive case is \(25,36,49\) (roots \(5,6,7\)), giving the triangle \(6,19,30\). To see uniqueness, the all-even-root triple is \(4,16,36\) and fails; for two odd-root squares the pairs are \(9,25\), \(9,49\), \(25,49\), and only the last with 36 gives strict inequalities. Hence all \(Q_n\) through 29 are triangle-free, while \(Q_{32}\) is not.

Let \(\beta(Q_n)\) be the minimum edge deletions for bipartiteness. Matching lower and upper certificates give:
  
| \(n\) | \(\beta(Q_n)\) | lengths of an edge-disjoint odd-cycle packing | Hamilton paths up to reversal | Hamilton cycles up to rotation and reversal |
|---:|---:|---|---:|---:|
| 25 | 2 | 5, 7 | 10 | 0 |
| 29 | 3 | 5, 5, 5 | 19 | 0 |
| 32 | 5 | 3, 5, 5, 7, 7 | 392 | 1 |

Every odd cycle needs a deletion, so the displayed packings are dual lower certificates; explicit cuts with exactly those costs are checked in the replay. In \(Q_{25}\) the packing uses \(1,3,13,12,24\) and \(1,8,17,19,6,10,15\). In \(Q_{32}\), one may delete just the triangle edge \(6\!-\!30\) to make a triangle-free graph with **exact** bipartization cost 4: four other packed odd cycles survive, and the optimal \(Q_{32}\) cut loses one uncut edge. The small graphs are far from extremal for the \(N^2/25\) bound. The transferable idea is the matching odd-cycle packing and cut, not a numerical approximation to equality.

This separates three thresholds that can otherwise blur together: the [\(K_{3,3}\) subdivision at 25](../pollock_pell_square_letters_20261128/README.md) is itself bipartite even though \(Q_{25}\) is not; triangles enter at 30; the first Hamiltonian necklace enters at 32. These use the same square alphabet at orders 25 through 32 but different global contacts. The order-32 census replays all nontrivial Hamilton paths; the [classical 32-cycle problem](https://faculty.weber.edu/aghoreishi/Math2925_F25/Math%202925%20Problem%20Solution%20Presentation.pdf) provides independent context.

## 3. Erdős 51: an exact arithmetic replacement appears as a unique square edge

[Overnight least-preimage theorem](../conjectures_io_totient_inverse_low_valuation_20261129/README.md). At the two main anchors,
\[
\min\varphi^{-1}(20)=25,\qquad
\varphi(32)=16,\qquad
\min\varphi^{-1}(16)=17.
\]
Here 25 is already an odd least lift; 32 has a smaller odd lift that is literally adjacent in \(Q_{32}\), because \(32+17=49\). This is the \(k=4\) case of the prime replacement \(2^{k+1}\mapsto 2^k+1\) when \(2^k+1\) is prime. Both have totient \(2^k\), and the prime is globally least since \(\varphi(m)\le m-1\) for \(m>1\).

**Exact uniqueness in this family.** The two potential lifts are square-sum adjacent if and only if \(3\cdot 2^k+1\) is square. For \(k\ge1\) its only solutions are \(k=3,4\). At \(k=1,2\) check directly. For \(k\ge3\) put \(u=(y-1)/2,\ v=(y+1)/2\). They are consecutive and coprime, with \(uv=3\cdot2^{k-2}\), so the odd one is 1 or 3 and the even one is a power of 2. The pair with odd factor 1 is impossible because it would lose the factor 3; the other choices are \(2,3\) and \(3,4\). They yield \(y=5,7\). Thus the two arithmetic edge candidates are \(16\!-\!9\) labelled 25 and \(32\!-\!17\) labelled 49. The former is a **false exit** for the totient inverse: \(9\) is composite with \(\varphi(9)=6\), and the actual least lift for 8 is 15. The latter is the **only** edge of this form whose odd endpoint is prime.

The same mod-49 row from §1 therefore sees two different effects: its unit group has even size 42, but doubling realizes only its odd half of size 21; at graph order 32 the integer reflection of the dyadic endpoint 32 is the genuine totient replacement 17. Neither fact is implied by the other. Keeping orbit order, full group order, and interval membership separately is the useful principle. It parallels the [Pollock square-label lift](../pollock_pell_square_letters_20261128/README.md) and the [Moore pentagon packing](../moore_chanpak_pentagon_packing_20261128/README.md): an arithmetic letter can survive a change of model without making the admissible moves identical.

Run **python3 replay.py** for the path and cycle census through 32, cuts and packings, the 2,520 phase choices, the finite squarefree check, and the small inverse-totient certificates.
