# Five labels, fifteen Petersen mirrors, and the nine-fourths chart

## An exact recurrence of 15/16

Put uniformly random arrows on the 10 pairs of five labels. Index a reversing involution by the pair of transpositions it moves, e.g. \((12)(34)\). These are literally the 15 edges of \(\mathrm{KG}(5,2)\), the Petersen graph: a vertex is a duad and adjacent duads are disjoint. All 15 involutions belong to \(A_5\); the stabilizer of one has order 4. None can be an automorphism of an oriented tournament.

Each involution reverses exactly \(2^6=64\) labeled tournaments. Two of the six free arrow bits are in the interchanged duads themselves, two are comparisons across those duads, and two are comparisons to the fixed fifth label. Thus if \(R(T)\) counts reversing involutions,
\[
\mathbb E R(T)=\frac{15\cdot64}{2^{10}}=\frac{15}{16}=\frac{V_4}{V_5}.
\]
This is an **incidence mean**, not the probability of having a mirror. An arrow mask with zeros pointing forward and coordinate order \(01,02,03,04,12,13,14,23,24,34\) gives the following certificate (minimum mask per ordinary class):
\[
\begin{array}{c|rrrrrrrrrrrr}
m &0&2&4&5&8&9&10&11&12&40&41&76\\
|\operatorname{Aut}|&1&3&1&3&1&1&1&3&1&3&1&5\\
R&1&0&0&3&1&0&1&0&1&3&1&5
\end{array}
\]
To reproduce: for each mask, generate its 120 relabelings, reversing the orientation bit whenever a pair's labels reverse; take the minimum as the class index. Count relabelings fixing the mask; among involutions count those taking it to its bitwise complement. Consequently \(R=0,1,3,5\) occurs on \(320,600,80,24\) boards, respectively. The label-level probability of a mirror is \(11/16\), not \(15/16\); the difference \(1/4\) is exactly repeated incidence mass.

Signed Burnside explains \(8:2\) without the labeled census. For ordinary Burnside the only contributing types are identity, 3-cycle, 5-cycle, giving \((1024+20\cdot16+24\cdot4)/120=12\); converse Burnside has only the 15 double transpositions, giving \(15\cdot64/120=8\). So 8 self-converse and 2 pairs (4 individual non-self-converse classes), or 10 classes after merging. At all orders automorphisms have odd order and are even permutations, so an ordinary orbit always lifts to two \(A_n\)-orbits. An involutive anti-automorphism of a self-converse order-\(n\) tournament has \(\lfloor n/2\rfloor\) transpositions; one exists by taking the 2-part of any reversing permutation, whose square has odd order. Thus converse fixes both lifted orbits when \(n\equiv0,1\bmod4\) and swaps them when \(n\equiv2,3\bmod4\). At five the 24 \(A_5\)-orbits have 16 fixed and 4 swapped pairs. Odd relabeling always exchanges the two lifts.

## The maximum means among orders with a nonzero denominator

For orders 1–10 the respective (all, self-converse) counts are
\[
(1,1),(1,1),(2,2),(4,2),(12,8),(56,12),(456,88),(6880,176),
(191536,2752),(9733056,8784).
\]
For ordinary Burnside use all-odd partitions, contributing exponent \(\sum(a_i-1)/2+\sum_{i<j}\gcd(a_i,a_j)\). For signed Burnside let \(n=2m+\epsilon\); allowable cycle lengths are \(2a_i\) with each \(a_i\) odd, and the possible single fixed point. Odd cycles of length \(>1\) give an inconsistency on their own pairs, as do two fixed points. A cycle of length divisible by 4 gives an inconsistency on antipodal pairs. Conversely, every unordered pair orbit for an allowed type satisfies orientation consistency: non-antipodal orbits have even length without swapping ends, and an antipodal orbit swaps ends in odd length. Exponent \(m+\epsilon\,\#\{i\}+2\sum_{i<j}\gcd(a_i,a_j)\).

For large orders an easy explicit bound suffices. There are at most \(2^{m(m+\epsilon)}\) boards per reversing permutation by bounding the number of orbits by \((\binom n2+m)/2\), using exactly \(m\) as an upper bound on fixed duads. The proportion \(c_m\) of permutations of allowed types is the coefficient of \(z^m\) in \(\exp(\sum_{a\text{ odd}}z^a/(2a))\). We have \(c_0=1\) and \(m c_m=\frac12\sum_{a\le m,\ a\mathrm{\ odd}}c_{m-a}\); induction gives \(c_m\le1/2\) for \(m\ge1\). Since total classes are at least \(2^{\binom n2}/n!\), the self-converse fraction is bounded by \(n!/(2\cdot2^{\binom n2-m(m+\epsilon)})\). At 11 and 12 it is less than \(2/3\), and it decreases on each parity rail thereafter. Hence order five uniquely maximizes the ratio self-converse / converse pairs among orders with any converse pair.

## The shared four-bit space, with two different quadratic readings

Use the cut-switch group \(W\) of even subsets of the five labels, where the even representative is chosen modulo complement. It has 16 points. Its natural quadratic reading is \(q(x)=|x|/2\bmod2\), polar form \(B(x,y)=|x\cap y|\bmod2\). It is nondegenerate: in the whole five-bit dot product the orthogonal complement of \(W\) is spanned by the odd all-ones vector. The five nonzero zeros are the five complements of singleton sets. They sum to zero and any four form a basis. Therefore its isometry group is exactly \(S_5\); \(A_5\) is its even half. The other ten states are the duads, i.e. edges of \(K_5\); polar bit 0 between two distinct duads means a Petersen edge, and polar bit 1 means incident edges of \(K_5\). In particular \(15=5+10\) is the orbit split of the nonzero cut switches, whereas Petersen's 15 edges form a single \(A_5\)-orbit. They cannot be equivariantly identified even though both sets have size 15.

There are ten alternate quadratic readings \(q_e(x)=q(x)+B(e,x)\), indexed by the ten edges \(e\) of \(K_5\). Each accepts nine nonzero states (value 0). For an old singular state \(x\) (a singleton complement), six charts accept it: the edges avoiding that singleton. For a duad \(x\), six charts accept it: the edges meeting it at exactly one end. In any given chart, the accepted states are 3 of the old five and 6 of the old ten. Thus **every nonzero state, of either type, survives exactly \(3/5\) of the charts**; the unbiased acceptance probability on the board, excluding zero, is \((15/16)(3/5)=9/16\). Any two charts share exactly five accepted states, since their symmetric difference is the support of a nonzero linear form and has size eight. If \(M\) records the ten chart tests as rows on the fifteen states, then \(MM^\mathsf T=4I_{10}+5J_{10}\). This gives all ten tests independent over \(\mathbb R\), but does not let ten linear averages recover all fifteen state weights.

Canonical \(K_{3,3}\) interpretation: write the six minus-type forms with polar form \(B\) as \(q+B(u,\cdot)\) with \(u=0\) or one of the five singleton complements. Their pairwise differences \(u+v\) are each nonzero state exactly once. Connecting pairs if \(q_e(u+v)=0\) puts the distinguished \(u=0\) and the two complements of endpoints of \(e\) on one shore, the other three on the other shore. The nine edges are exactly the nine accepted states. With no distinguished form, the ten readings are the ten unordered 3+3 cuts of the six forms. The graph of Petersen is the disjointness relation on the two extra shore seats, for shores containing the distinguished point.

A second \(K_{3,3}\) reading uses its cycle space, also four-dimensional. Choose 2×2 free entries of a 3×3 binary array with zero margins. The nine nonzero rank-one free arrays complete to the nine rectangles, and the six rank-two arrays to the six hexagons: any nonempty even subgraph of this cubic graph is a simple cycle (there cannot be two disjoint cycles on six vertices). Its determinant is again a plus-type quadratic form, so an isometry to the alternate four-bit reading exists. Beware: the cross edge labeled by \(u+v\) does not generally map linearly to the square obtained by deleting its endpoints. Three such squares with one endpoint held fixed sum to zero; the three corresponding cross-difference labels sum to the fixed point plus the sum of the opposite shore and do not sum to zero for all three choices of fixed point. These are two readings, not an identification preserving every named incidence.

The literal graph ratio is \(9/4=\#\text{squares}/\dim Z_1(K_{3,3};\mathbb F_2)\), or \(4\cdot(15/16)\cdot(3/5)\). For \(K_{r+1,s+1}\) the number of rectangles is \(\binom{r+1}2\binom{s+1}2\); the number of general rank-one zero-margin states is \((2^r-1)(2^s-1)\). At \(r=s=2\) these coincide. Dividing rank-one state count by \(rs\) gives \(9/4\) uniquely there (factors \(1,3/2,7/3,\ldots\) strictly increase). This is not an exponent proof: asymptotic multiplication uses a three-factor tensor and allowable degenerations, not a two-factor finite chart. A two-consecutive-odd Collatz shortcut gives the same numeral via multiplicative slope \((3/2)^2\), again without transporting its theorem.

## What full cut switches do to Hamiltonian paths

There are 64 labeled switching classes, each of 16 tournaments. They break into exactly two \(S_5\)-orbits, of 24 and 40. The first is the transitive switching orbit: a cut preserves transitivity exactly when its two shores form contiguous blocks in the original order, rotating it, so exactly 5 out of its 16 boards are transitive; there are \(120/5=24\) classes. For the other use the mask 2 (flip arc 02); relabel and minimize each mask over the 16 cuts to obtain 40 distinct classes. Their stabilizers for the action on switching classes are \(C_5\) and \(C_3\) respectively. Arc-inversion parity is unchanged by a cut or converse at five, and toggled by odd relabeling; thus the two switching-class orbits split under \(A_5\) into \(12+12\) and \(20+20\).

Path enumerator (coefficient is number of switches, power is path count):
\[
5z+5z^9+5z^{11}+z^{15},\qquad 3z^3+6z^5+3z^9+3z^{13}+z^{15}.
\]
Certificate: for masks 0 and 2, XOR each cut mask (bit 1 iff endpoints are on different shores), then among the 120 vertex permutations count those whose four consecutive arrows all agree. Equal means \(15/2\), but second moments \(155/2\) and \(72\). Both switching types reach 15 paths, so maximum path count does not identify the type. This does not use any transfer of the quadratic chart bit to a Hamiltonian count.

Over the reals, the earlier 4+6 score/circulation splitting is another exact use of \(A_5\): edge flows on \(K_5\) are \(\bigwedge^2(\mathbb R\oplus U)=U\oplus\bigwedge^2 U\) for the standard real four-space \(U\). The latter six-space splits by Hodge star into two 3D rotation spaces; odd relabeling reverses orientation of \(U\) and exchanges them. A 5-cycle rotates two orthogonal planes in \(U\) through \(72^\circ\) and \(144^\circ\). The Hodge halves see the sum and difference of these angles, giving the traces \(1-\varphi,\varphi\) in some order. This is where the golden ratio is forced by symmetry, not by the coincidence of several counts.

## Sources and provenance

- Prior repo: FIFTEEN-CODES-TWELVE-TOURNAMENTS-AND-FIVE-BALL-VOLUME.md (volume identity, Hamilton-spine cut coordinates, 15→12 readout).
- Royle, Praeger, Glasby, Freedman, Devillers: [Tournaments and even graphs are equinumerous](https://link.springer.com/article/10.1007/s10801-022-01197-0).
- [November matrix multiplication preprint](https://github.com/openai/math/tree/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026); the finite calculation here is independent of its exponent claim.
