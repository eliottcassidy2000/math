# Cusp packets as a tournament complexity dictionary

This note uses the [fifteen rational-cusp profiles and their arithmetic gluing](mazur_cusp_overlap_fueter_polya_boundary_20261209.md), the [signed tournament transport](signed_transports_and_arithmetic_readouts_20261208.md), and the [cycle-packing account of Hamiltonian paths](../../06-writeups/research-document-for-mathematicians.md). All constructions below use the *whole* width list, not an arbitrary identification of fifteen torsion types with fifteen graph objects.

## 1. Two axes, and why there are three layers

Let \(X\) be the union of the sheets in the monodromy cycles over rational cusps. Mark the permutation \(T\) that rotates those sheets. A width-\(w\) cusp gives one \(w\)-cycle of \(T\), called a packet. For the marked permutation of *any* tournament board, its upper corner \((W,M)\) is the longest packet length and the number of packets of that length. In the Mazur atlas \((W,M)\) identifies the torsion type. In general it gives **depth and multiplicity**, not a classification. A packet is an orbit of a *specified transport*, not a directed cycle of the tournament's arrows. The three different objects are:

1. **Transport spectrum:** a multiset of packet lengths, or equivalently the counts \(\#\operatorname{Fix}(T^k)=\sum_{d\mid k} d\,m_d\), with \(m_d\) the multiplicity of length \(d\). Möbius inversion recovers every \(m_d\). \(W,M\) describe the upper corner. The return time of the whole board is the lcm of the widths, which need not equal \(W\).
2. **Relation constraints:** signed orbits of \(T\) on pairs of sheets. This layer determines how many independent arrow choices exist, where single-board symmetry is impossible, and how many closest orientations exist.
3. **Circuit packing:** the directed cycles formed by those arrow choices, and which are vertex-disjoint. This is what can control the count of Hamiltonian paths. Do not confuse multiplicity of a transport orbit with multiplicity of a directed circuit.

## 2. A complexity calculation on the relation layer

Write the widths \(w_1,\ldots,w_r\). On the edge set (unordered pairs) the simultaneous rotation has:

- \(\gcd(w_i,w_j)\) orbits between distinct packets \(i,j\), each length \(\operatorname{lcm}(w_i,w_j)\), all with sign \(+1\). Label a pair by \(x-y\bmod\gcd(w_i,w_j)\). This is retained information about *relative* phase. If rotations of the two packets were independent, only one orbit would remain.
- Inside each length-\(w\) packet, \(\lfloor(w-1)/2\rfloor\) positive orbits of length \(w\), indexed by non-antipodal circular distance. If \(w\) is even there is also one **negative** antipodal orbit of length \(w/2\). After that many steps its edge has returned with endpoints exchanged. This is the local form of the [odd-order obstruction for tournament automorphisms](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/tournaments-with-a-given-automorphism-group/CF0B648313DD8BE07D726932193D9044).

Let \(B\) be the number of positive orbits and \(R\) the number of negative ones. Let \(E(S)\) be the number of edges whose orientation in a tournament \(S\) disagrees with its one-step translate \(TS\). Transport arrows around each edge orbit. Parity of the number of disagreements must be even on a positive orbit and odd on a negative orbit. Conversely, any choice of positions with the required parity is realized by two assignments of arrows, according to the initial arrow. Independence of edge orbits gives the full polynomial
\[
\sum_S z^{E(S)}
=\prod_{\text{edge orbits }O}
\big[(1+z)^{|O|}+\operatorname{sgn}(O)(1-z)^{|O|}\big].
\]
In particular:
\[
\min_S E(S)=R,\qquad
\#\operatorname{argmin} E
=2^B\prod_{i:\,2\mid w_i}w_i.
\]
Every even packet contributes exactly one unavoidable defect, not one per sheet. The minimizer count is not a count up to isomorphism; the sheet names and the transport are kept fixed. The result is for the one-step transport, not for simultaneous minimization against all powers. When \(R=0\) the \(2^B\) minimizers are exactly the invariant tournaments.

### The gcd Gram matrix and the relative phase axes

Let \(b_d=\#\{i:d\mid w_i\}\). By \(\sum_{d\mid n}\varphi(d)=n\), the interaction matrix \(G_{ij}=\gcd(w_i,w_j)\) is the Gram matrix of the vectors \((\sqrt{\varphi(d)}\,1_{d\mid w_i})_d\). Its rank is the number of distinct widths: sort the distinct widths and restrict their divisor-feature matrix to columns indexed by the same widths to get a triangular matrix with nonzero diagonal. The phase budget is exactly
\[
 B=\tfrac12\left(\sum_d\varphi(d)b_d^2-r-R\right).
\]
Here the sum of off-diagonal entries counts inter-packet choices, and the internal distance counts account for the correction. This is a second moment of **shared periods**, not a sum of independent scores. It also gives a hierarchy: \(M=b_W\) is the top coordinate, while all lower \(b_d\) record which packets meet on a common clock. The \(b_d\) recover the entire list by descending inversion.

## 3. Apply the rule to all fifteen arithmetic profiles

In the table \(D_n=C_2\times C_n\), \(N=\sum_i w_i\) is the number of sheets over rational cusps, and \(K=\prod_{2\mid w_i} w_i\). The last two columns mean \(R\) unavoidable defects and \(2^B K\) minimizing orientations.

| Type | Rational widths | \((W,M)\) | \(N\) | \(B\) | \(R\) | \(K\) |
|---|---|---:|---:|---:|---:|---:|
| C1 | 1 | (1, 1) | 1 | 0 | 0 | 1 |
| C2 | 1, 2 | (2, 1) | 3 | 1 | 1 | 2 |
| C3 | 1, 3 | (3, 1) | 4 | 2 | 0 | 1 |
| C4 | 1, 1, 4 | (4, 1) | 6 | 4 | 1 | 4 |
| C5 | 5, 5 | (5, 2) | 10 | 9 | 0 | 1 |
| C6 | 1, 2, 3, 6 | (6, 1) | 12 | 12 | 2 | 12 |
| C7 | 7, 7, 7 | (7, 3) | 21 | 30 | 0 | 1 |
| C8 | 2, 4, 8, 8 | (8, 2) | 22 | 29 | 4 | 512 |
| C9 | 9, 9, 9 | (9, 3) | 27 | 39 | 0 | 1 |
| C10 | 5, 5, 10, 10 | (10, 2) | 30 | 47 | 2 | 100 |
| C12 | 2, 6, 12, 12 | (12, 2) | 32 | 42 | 4 | 1728 |
| D2 | 2, 2, 2 | (2, 3) | 6 | 6 | 3 | 8 |
| D4 | 2, 2, 4, 4 | (4, 2) | 12 | 16 | 4 | 64 |
| D6 | 2, 2, 2, 6, 6, 6 | (6, 3) | 24 | 48 | 6 | 1728 |
| D8 | 8, 8, 8, 8 | (8, 4) | 32 | 60 | 4 | 4096 |

- **A 5+10 cut that is not the old odd-group cut.** Exactly \(C_1,C_3,C_5,C_7,C_9\) have zero edge defect. Here that agrees in membership with the odd cyclic types, but the proof is a property of *each monodromy width*, not the order of the torsion group acting on itself. It does not coincide with the 8+7 all-rational-cusp cut: only \(C_1,C_3\) belong to both positive classes.
- **Level 8 measures overlap rather than population.** \(C_8,D_8\) each have four rational cusps and four negative orbits. The shift from mixed widths \(2,4,8,8\) to \(8,8,8,8\) changes \(B\) from \(29\) to \(60\) and the number of nearest labeled boards from \(2^{38}\) to \(2^{72}\). Conversely \(D_6\) has more separate forced defects than \(D_8\) (six versus four), but fewer free choices (48 versus 60). Depth, multiplicity, freedom, and frustration are genuinely different.
- **Galois coherence is an extra constraint.** Cyclotomic multiplication \(U_u:(a,b)\mapsto(ua,b)\) has \(U_uTU_u^{-1}=T^u\) on sign-quotiented marks. On an odd rational packet, conjugation \(u=-1\) is a reflection with one fixed sheet. With at least two such packets, one of length at least three, this involution is neither an automorphism of any tournament on the marked set (it swaps endpoints on some edge), nor an anti-automorphism (the edge between two fixed sheets is unchanged). This applies to \(C_3,C_5,C_7,C_9\) although the single transport \(T\) admits invariant boards. Representing *all* transports with a single global preserve/reverse bit therefore fails even in odd cases. The obstruction sits on an inter-packet edge. For the unrelated level-8 quadratic cusp exchange, see the previous [marked Kummer comparison](absolute_shtuka_kummer_torsor_overlap_20261209.md).
- **Not a criterion for rational interior.** At prime level \(p\ge5\) there are \(m=(p-1)/2\) rational packets of width \(p\). Thus \(B=m(p-1)/2+p\binom m2\) and \(R=0\), whether the moduli curve has a rational noncusp or not. At \(p=5\), \(B=9\); at \(p=11\), \(B=135\), although \(X_1(11)\) has no rational noncusp. More relational freedom at the boundary need not give smooth rational realizations.

## 4. The first missing coordinate for Chan–Pak is pairwise circuit overlap

By [Grinberg–Stanley](https://arxiv.org/abs/2307.05569), the number \(H\) of directed Hamiltonian paths is
\[
H(S)=\sum_{P}2^{|P|},
\]
over collections of disjoint directed odd cycles of length at least three, including the empty packing. Thus with \(c_\ell\) the count of length-\(\ell\) directed cycles and \(p_j\) the number of \(j\)-cycle packings,
\[
H=1+2\sum_{\ell\ {\rm odd},\ \ell\ge3}c_\ell+4p_2+8p_3+\cdots.
\]
The hierarchy is a concrete way to separate complexity by levels: the univariate census is a first moment, the pair compatibility graph is the missing second relational statistic, and its higher cliques count exactly the higher packings. The all-orders condition does not need extra hyperedges once all pairs of *actual directed cycles* have been included. This is the same design pattern as the [Petersen/Richelot comparison](mazur_three_five_petersen_richelot_boundary_20261209.md) in keeping a chosen family of subsets and their true incidence, not an identification of those subsets with arithmetic cusp labels.

**Sharp six-vertex witness.** On vertices \(\{0,\ldots,5\}\), orient every edge downwards except the listed ascending edges.
- \(A:\ 03,05\). Its directed triangles are \(031,032,051,052,054\) and its directed pentagons are \(05321,05421,05431,05432\).
- \(B:\ 01,05,13\). Its directed triangles are \(013,132,052,053,054\) and its directed pentagons are \(05132,05213,05413,05432\).

Both have sorted outdegrees \(1,2,2,2,4,4\); their *full* directed odd-cycle census is identical, with upper corner \((5,4)\). All triangles of \(A\) meet vertex 0; \(B\) has exactly one disjoint pair, \(132\) and \(054\). Their Hamiltonian counts are therefore **19 and 23**. Below six vertices every packing has size at most one, so no witness of this kind can be smaller. Even specifying a common nonidentity transport is no cure: append a directed triangle by an ordered join and mark its rotation, leaving the six original vertices fixed. Both ordered joins then have the same transport, same cycle census, Hamiltonian counts \(57,69\). Taking \(k\) ordered copies of \(A\) or \(B\) also keeps the census identical and yields ratio \((23/19)^k\), because both the census addition and the path-count multiplication follow from all cross-edges of a join pointing forwards. The absolute gap need not be small even if the two axes, the full cycle profiles, and degrees agree.

For the [Chan–Pak value question](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), the next useful target is to vary the **packing coefficients** while holding the cheap marginals fixed. Controlling shifts by four in the first pair layer is an exact six-vertex prototype, not an eventual interval theorem. For the arithmetic program the analogous lesson is to keep the marked overlap operators, not just their cycle sizes or the existence of locally good orientations.

### Reproduction

The phase table uses the rational cusp lists from the previous note; evaluate \(B\) by summing \(\lfloor(w_i-1)/2\rfloor\) and all pairwise gcds, and \(R,K\) by scanning even widths. For the witness, enumerate each 3- or 5-subset with its smallest vertex first, check each directed cyclic ordering, and count disjoint pairs. The table and witness were checked by exact integer enumeration.
