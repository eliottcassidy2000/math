# Metagraph mass, dyadic node counts, and exponentially growing parallel bundles

2026-11-30. **PROVED:** paired Burnside divisibility, the exact endpoint-marked composition function, and the two growing bundle families. **FINITE-EXACT:** the complete merged parallel-line census through order seven and the seven-site seed. No all-class closed form or unconditional connectivity claim.

## 1. Three ways to count, and where evenness holds

For a fixed directed Hamiltonian path at order \(n\), the \(n-1\) path arrows are already prescribed. The tiling cube therefore has \(2^m\) points for \(m=\binom{n-1}{2}\). The **labelled tournament** cube has \(2^{\binom n2}\) points. Merging converse classes neither creates nor deletes an actual tiling. See the [existing literal-line conventions](../session151_spectrum_metagraph_20261103/metagraph/STRUCTURE.md) and [reflection-paired network](../metagraph_network_invariants_20261021/PROOF.md).

The ordinary class \(T\) has odd tiling mass \(H(T)/|\operatorname{Aut}T|\): the path count is odd by [Rédei–Berge](https://arxiv.org/abs/2307.05569); automorphisms act freely on ordered paths and form an odd-order group. The latter follows because an involution would swap some two vertices and reverse their common arrow. A merged node \(U\) has mass \(\mu(U)=rH(T)/|\operatorname{Aut}T|\), where \(r=1\) in the self-converse case and \(r=2\) otherwise. Its underlying **labelled orientations** instead number \(r n!/|\operatorname{Aut}T|\). This gives an exact bridge between the two totals:
\[
 \sum_U\mu(U)=2^{\binom{n-1}{2}},\qquad
 \sum_U\frac{n!}{H(T_U)}\,\mu(U)=2^{\binom n2}.
\]
In probabilistic terms a uniform tiling samples classes with likelihood ratio \(2^{n-1}H(T)/n!\) relative to the uniform labelled tournament. The distinction is not a global correction per class: the relative bias depends on the actual path count.

**Dyadic node theorem.** Write \(n=2h+\epsilon\), \(\epsilon\in\{0,1\}\). If \(t_n\) is the ordinary class count, \(s_n\) the self-converse count, and \(u_n=(t_n+s_n)/2\) the merged count, then
\[
 2^{\lfloor(n-1)/2\rfloor}\mid t_n,\qquad
 2^{h-1+\epsilon}\mid s_n,\qquad
 2^{h-2+\epsilon}\mid u_n\quad(n\ge3).
\]
Thus the ordinary count is even from order three. The merged count is even at order three and every order \(n\ge5\), but **order four has three merged nodes** (four ordinary classes, two self-converse). Order one and two each have a single node.

Here is a direct cycle-index proof, in the spirit of [Harary–Palmer's self-converse enumeration](https://www.cambridge.org/core/journals/mathematika/article/abs/enumeration-of-selfconverse-digraphs/F8C5DEB410F2383274BF5080BB3A24F9). In the ordinary Burnside sum only odd cycle lengths \(l_1,\ldots,l_k\) contribute: any even cycle would interchange an antipodal pair. An odd permutation has no internal orientation conflict and its number of unordered edge orbits is
\[
 E=\frac{n-k}{2}+\sum_{i<j}\gcd(l_i,l_j).
\]
This counts distance classes inside each odd cycle and relative offsets across cycles. In the contribution \(2^E/z\), with \(z=\prod_l l^{m_l}m_l!\), the denominator has \(v_2(z)\le k-1\) since \(\prod m_l!\) divides \(k!\). Thus each term has valuation at least
\[
 (n-k)/2+(k-1)(k-2)/2\ \ge\ \lfloor(n-1)/2\rfloor,
\]
using \(k\equiv n\bmod2\).

For the twisted sum counting self-converse classes, average the number of orientations fixed by relabelling followed by global reversal. One can get this formula by subtracting ordinary Burnside from Burnside for \(S_n\times C_2\). The contributing cycle lengths are \(2l_1,\ldots,2l_k\) with \(l_i\) odd, plus exactly \(\epsilon\) fixed vertices. An odd cycle of length \(>1\) would have an odd edge orbit with no swap, an even half-length would return an antipodal edge with the wrong sign, and two fixed vertices would force an arrow to equal its reversal. Conversely the stated lengths make every orbit consistent. There are \(l_i\) orbits within an even cycle, \(2\gcd(l_i,l_j)\) across two, and one for each link to the optional fixed point. So
\[
 E=h+2\sum_{i<j}\gcd(l_i,l_j)+\epsilon k,
 \qquad v_2(z)\le k+(k-1).
\]
Each twisted term has valuation at least \(h+(k-1)(k-2)-1+\epsilon k\ge h-1+\epsilon\). The sum preserves the divisibilities, and the two bounds for \(t_n,s_n\) are equal. This proves the claim without guessing from small even values.

## 2. A function for the connections, not just the nodes

For merged endpoints \(U,V\), let \(b_{UV}\) be the number of literal blue lines and \(q_{UV}\) the number of reflection-pairs of black lines. Thus black multiplicity is \(2q_{UV}\), even at loops. Reflection has a fixed tile and commutes with tile complement, so a fixed complement-line is blue; otherwise its two black lines have the same merged endpoints. Loops are counted once in these multiplicities and twice in vertex mass.

One usable size-indexed observable is the **bundle polynomial**
\[
 \mathcal B_n(x,y)=\sum_{\{U,V\}\,:\,b_{UV}+q_{UV}>0}
      x^{b_{UV}}y^{q_{UV}},
\]
where diagonal pairs are allowed. It distinguishes the forced black double from further coincidences: \(q\ge2\) means at least two different reflection-pairs hit the same endpoints. The endpoint-labelled version retains a formal symbol for \(\{U,V\}\); it is used to generate the literal catalogue. The previous [alignment recurrence and score projections](../session314_metagraph_constraint_algebra_20261113/ALIGNMENT_RECURRENCE.md) compute other useful compressions; the following factorization uses ordered strong components rather than sorted score.

### An exact row function by composing pointed mates

Write a tournament as its unique ordered word of strong components \(T=T_1\to\cdots\to T_j\). Orient all arrows from earlier to later blocks. An ordinary Hamiltonian presentation of \(T\) is exactly an independent choice of presentation on each component; automorphisms fix each component setwise. For a local Hamilton path \(P\) of \(T_i\), reverse its path arrows only, and mark in the result the old ordered endpoints \((\mathrm{first}(P),\mathrm{last}(P))\). Define \(f_i(W)\) to count ordinary path presentations on \(T_i\) whose **pointed** path-reversed result has type \(W\). Use oriented isomorphism, *not* converse merger before composing. The two marked vertices can be the same for a singleton.

For a tuple \(\mathbf W=(W_1,\ldots,W_j)\), let \(\Gamma(\mathbf W)\) glue the pointed tournaments in that same order and reverse just the junction edge from the last mark of each block to the first mark of the next. Then the number of source darts from the single ordinary class \(T\) to the merged node \(V\) is precisely
\[
 K_T(V)=\sum_{\mathbf W:\,[\Gamma(\mathbf W)]_{\rm conv}=V}
                   \prod_i f_i(W_i).
\]
Path-only reversal differs from the native move by global converse, which is merged at the end. Local oriented isomorphisms preserving both ports extend to the global target, since the junction arrows are the only cross exceptions. Conversely every source presentation enters exactly one such summand. For a non-self-converse source double \(K_T\) to get merged darts, all black. For a self-converse source retain the individual local presentation masks within \(f_i\): reflection fixes the full frame precisely when opposite blocks have reflected masks and a central block has a reflection-fixed mask. This gives the blue portion by the same composition restricted to fixed tuples; the complement is black. If the target is the source, two such darts constitute one loop. This is an exact recursion for decomposable sources; for a strong source its pointed catalogue still has to be computed. It specifies *why* independent repetitions can multiply an edge multiplicity rather than merely increase the number of vertices.

## 3. The observed and the inevitable large bundles

The replay builds the entire merged graph through seven and writes every parallel bundle to a five-column TSV on request. Numbered masks are lexicographic nonpath-bit masks, minimized first over all Hamilton views and then over converse.

| Order | Ordinary | Self-converse | Merged | Occupied pairs (incl. loops) | Black \(\ge4\) | Blue \(\ge2\) | Largest literal bundle |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 2 | 2 | 1 | 0 | 0 | 1 |
| 4 | 4 | 2 | 3 | 3 | 0 | 0 | 2 |
| 5 | 12 | 8 | 10 | 20 | 0 | 0 | 2 |
| 6 | 56 | 12 | 34 | 183 | 48 | 4 | 14 |
| 7 | 456 | 88 | 272 | 6076 | 1599 | 10 | 16 |

At size six the 14-line pair is \((42,92)\); at size seven the two 16-line pairs are \((921,1340),(1336,1340)\). They are all black. At seven, pair \((1368,2969)\) already has both two blue and six black lines, so even the color channels need not separate endpoint support.

**Exponential growth at actual endpoints.** A seven-vertex strong seed has rows \((26,28,41,112,100,67,7)\), \(H=171\), automorphism order 3, and 57 tilings. Its catalogue has eight different presentations sharing the *same pointed mate type*, as explicitly listed in the replay. The automorphism calculation and the eight port-preserving isomorphisms are checked directly, not inferred from matching heights.

* Put \(k\) copies of the seed in an ordered join after a nonempty transitive wing. This source cannot be self-converse, since its first component is a singleton and its last is strong of size seven. Independent choices of the eight pointed frames give \(8^k\) ordinary literal lines to one merged target; their converse mates supply a further \(8^k\). There are at least \(2\cdot 8^{\lfloor(n-1)/7\rfloor}\) black lines at one pair for every \(n\ge8\), by choosing the wing length in \(1,\ldots,7\).
* Arrange \(k\) copies on the left, a central transitive chain (possibly empty), and their converses on the right in reverse block order. Choose the \(k\) left frames independently; the right frames are forced by reflection. Every outcome is blue, and pointed gluing sends all to the same merged target. For \(n\ge14\) this gives at least \(8^{\lfloor n/14\rfloor}\) blue lines at one pair.

Both source constructions have more than one strong component. A source Hamilton path starts in the first and ends in the last, so complementing nonpath arrows reverses its endpoint arrow and closes the path. Therefore the common target is strong and distinct from the source: these are parallel edges between different nodes, not only self-loops. The black lower bound is not a restatement of the doubling rule, and the blue family shows that true parallelism is not confined to black lines. Equality or asymptotic optimality is not claimed.

Run python3 replay.py parallel.tsv to generate the full list of parallel bundles through order seven. The Python verifier also compares Burnside with the literal small atlas, checks dyadic divisibility through order 22, and replays one and two copies of the pointed seed in each color.
