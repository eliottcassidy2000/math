# The perfect center 28: distance, the area-840 triangle, and the last two markers

**December 1, 2026.** Builds on the [28/29-center XOR threshold](../moore57_information_transport_20261201/README.md), the [perfect-number arc straddlers](../chanpak_e31_physical_20261122/README.md), the [Forcade arc-hypercube session](https://github.com/eliottcassidy2000/math/commit/1d2e4648ff17934518f7247fe313b6ce8fe2f62b), and the [15–112–113 archaeology](https://github.com/eliottcassidy2000/math/commit/a5ee3473586902654c5e76257dca8e0ee2126d13). The degree-57 statements are conditional on a Moore graph; the six-vertex tournament and the Hoffman–Singleton census are exact finite results. The proof does not assume the existence of a weight-58 word.

## 1. Quantify rather than just detect a collision

In a degree-\(d\) Moore graph on \(d^2+1\) vertices, define \(E(S)=A1_S\) over \(\mathbb F_2\), the XOR of its marked neighborhoods. Write \(w=|S|\) and \(m_v=|N(v)\cap S|\); \(e(S)\) counts edges spanned by \(S\). The exact pair budget is
\[
 \sum m_v=dw,\qquad
 \sum\binom{m_v}{2}=\binom w2-e(S).
\]
Since \(\mathrm{wt}(E(S))=dw-2\sum\lfloor m_v/2\rfloor\), one gets
\[
 \mathrm{wt}(E(S))\ge w(d+1-w)+2e(S).
\]
Equality holds precisely when every \(m_v\le2\): this is exactly equality termwise in \(\lfloor m_v/2\rfloor\le\binom{m_v}{2}\). Equality in the bound with the \(2e(S)\) term omitted additionally requires independence.

Now specialize to \(d=57\). Let \(S,T\) be distinct sets of 28 centers, and put \(j=|S\setminus T|\). The symmetric difference has size \(2j\); its XOR equals the disagreement of the two outputs. Hence
\[
 d_H(E(S),E(T))\ge 4j(29-j),
 \qquad 1\le j\le28.
\]
Unlike a one-number minimum-distance summary, this keeps the number of changed centers. The two ends reflect by \(j\mapsto29-j\). Both have lower bound **112**; the interior has strict excess. The minimum is attained by exchanging one center for a nonadjacent one with 27 other centers fixed. Their two neighborhoods overlap at exactly one site, so their XOR has weight \(2(57-1)=112\). Therefore **the set of outputs for exactly 28 centers has minimum Hamming distance 112**, allowing unique nearest-word correction of up to 55 corrupted output bits (no efficiency of nearest-word search is claimed). This is stronger than the earlier noiseless inversion. A different nearest pair, with disjoint center sets, can attain 112 only if their 56-center union is independent and no neighborhood meets it more than twice. We analyze that particular endpoint below.

At the one-sided threshold the lower weights are \(28(58-28)=840\) and \(29(58-29)=841\). At 29 centers, two disjoint halves can first collide, exactly when their 58-center union has zero adjacency syndrome; then every neighborhood meets the union zero or two times. This is the [earlier list bound](../moore57_information_transport_20261201/README.md), now adjacent to an exact distance guarantee below it.

## 2. Why the perfect center and the earlier triangle fit exactly

Put \(q=2^p-1\), \(P=2^{p-1}q=q(q+1)/2\). When \(q\) is prime, \(P\) is perfect by [Euclid IX.36](https://www.math.clarku.edu/~djoyce/java/elements/bookIX/propIX36.html). The formal degree for which the noiseless threshold is \(P\) is \(2P+1=q^2+q+1\). Among the even perfect centers this matches an allowed odd diameter-two Moore degree only at \(P=28,\ q=7\), degree 57, by [Hoffman–Singleton's degree list](https://doi.org/10.1147/rd.45.0497). In particular the previously studied exponent-31 straddler is an exact tournament result, not a Moore radius at that exponent. At \(P=28\) the divisor sum \(1+2+4+7+14=28\) also says \(\sigma(P)=56\), exactly the branch width and the maximum symmetric-difference size of two 28-sets; the coding formula is proved by pair budgets, not by the divisor identity.

The Forcade-style arc count and a fixed path expose the same triangular number in different ways: \(P=\binom{q+1}{2}\) counts all pairs on \(q+1\) vertices, and it counts the free arcs after fixing a path on \(q+2\) vertices. At \(q=7\) these are 28 bits on eight vertices or the 28 free sites of the nine-vertex path tiling. This does not mean every code output is a tiling.

For **every** triangular \(P=q(q+1)/2>0\),
\[
 (2q+1,\ 4P,\ 4P+1)
\]
is a primitive Pythagorean triple, since \((4P+1)^2-(4P)^2=8P+1=(2q+1)^2\) and the last two entries are consecutive. Its area is \(2P(2q+1)\). The symbolic last-safe weight for degree \(2P+1\) is \(P(P+2)\), and the two quantities agree iff \(P=4q\), hence **iff \(q=7\)**. Thus the old triple \((15,112,113)\) supplies the exact values from part 1: the even leg is the minimum distance, and the area 840 is one below the first collision-output weight. This is a unique arithmetic match in the whole triangular family, not just one in a table of small numbers.

The older physical-straddler question also works literally at the small perfect center: the out-neighbor rows
```
32,9,3,5,15,30
32,41,3,5,15,28
```
differ only on \(\{1,5\}\) (zero-indexed) and have 27 and 29 Hamiltonian paths by subset DP. This is the single-arc counterpart to the older exponent-31 certificate; it does not change any center-code word into a Hamiltonian count.

## 3. The far endpoint has at most two candidate extensions

Call an independent set \(U\) a cap here if every neighborhood meets it at most twice. Take \(|U|=56\), the case from the far endpoint of the 28-center distance bound. Each vertex of \(U\) has 55 midpoint neighbors, one for each other cap vertex, and exactly **two** private neighbors (a private neighbor meets \(U\) in only that vertex). These are distinct across the centers. Let \(M\) be the 1,540 midpoint vertices, \(Y\) the 112 private vertices, and \(Z\) the 1,542 remaining vertices with no neighbor in \(U\), apart from \(U\) itself. An extra center preserving the cap must belong to \(Z\) and avoid all of \(M\).

For \(z\in Z\), let \(b_M,b_Y,b_Z\) count its neighbors in those layers. There is one two-step route to each cap vertex. Its midpoint lies in \(M\) or \(Y\), accounting for two or one routes respectively. Therefore \(2b_M+b_Y=56\) and \(b_Z=1+b_M\). The candidate extensions are **exactly the degree-one vertices in \(G[Z]\)**.

Each such leaf chooses one of the two private neighbors of each cap center, giving a binary word of length 56. Two such words can agree in at most one coordinate, or their vertices would have two common neighbors. There cannot be three words: their three pairwise distances sum to at least \(3\cdot55\) but each coordinate contributes at most two. Thus there are at most two leaves. A full extension to a 58-cap occurs iff those two leaves have the **same neighbor in \(G[Z]\)**. If they have that neighbor, they are nonadjacent and cannot share a private neighbor, so both can be added. Conversely the two chosen extra centers must be nonadjacent and have no common private neighbor (it would then see three centers); their unique common neighbor must be their sole remaining neighbor in \(Z\). The resulting 58-cap automatically has even incidences everywhere, by the equality pair budget, so it is a word in \(\ker A\). This gives an exact local extension or rejection test and proves uniqueness of the 58-extension when there is one. It does not claim every 56-cap passes.

An exact consequence is that the number of extendible 56-caps must be \(1653 A_{58}\), where \(A_{58}\) is the number of weight-58 kernel words: a full 58-cap has \(\binom{58}{2}=1653\) two-deletions and no two full caps share a 56-subset. In Hoffman–Singleton the corresponding six-center caps give a remarkable control: the exhaustive replay finds **21,000** independent six-sets with no triple seen by a neighborhood, and **every one** has two residual leaves with the same neighbor. Each extends uniquely to a weight-eight word, giving \(21000/\binom82=750\), independently matching the [binary enumerator](../moore57_branch_rank_and_binary_code_20261201/README.md). Here \(\binom82=28\) is literally the number of ways to delete two markers from that smaller full cap. This small-model rigidity is a candidate test for degree 57, not an extrapolated theorem.

Run `node replay.js` for the Hamiltonian straddle, arithmetic identities, and exhaustive Hoffman–Singleton cap control.
