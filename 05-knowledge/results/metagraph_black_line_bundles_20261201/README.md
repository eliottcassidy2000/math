# Black-line bundles and converse switching at sizes 5–8

This continues the [half-pair and converse-orbit note](../f1_golden_half_pair_metagraph_20261201/README.md). We keep the same fixed Hamiltonian path and the same blue/black flip matching. The new question is what happens *after* each black edge has already been merged with its axis reflection.

## Three ways to merge

Write \(x\) for a tiling, \(\phi x\) for its bit complement, and \(\tau x\) for its axis reflection. Let \(C(x)\) be its tournament class. Reflection induces converse \(C\mapsto \bar C\), and \(\tau\phi=\phi\tau\). Since the axis has a fixed tile for \(n\ge3\), \(\tau x=\phi x\) is impossible. A black line orbit therefore has two lines, never one.

Mark a merged vertex **F** if it is a fixed (self-converse) class, and **P** if it is a pair of distinct converse classes. The following rule reconstructs the original abstract black multigraph with its converse involution, up to equivariant isomorphism:

* **F–F:** bundle by endpoints and retain the number of black orbits. Each orbit restores two lines with the same original endpoints, even for a loop.
* **F–P:** bundle by endpoints and retain the number. Each orbit restores one line to each member of P.
* **P–P:** choose a temporary sheet 0 and 1 at each vertex. Store both the number \(m_+\) of black orbits joining equal sheets and the number \(m_-\) joining opposite sheets. A positive loop restores one loop on each sheet. A negative loop restores **two edges between the sheets**. Non-loop signs depend on the sheet labels; loop signs and products along closed walks do not.

This uses the signed two-lift bookkeeping of [Bilu and Linial](https://arxiv.org/abs/math/0312022) on the P part, with actual fixed vertices retained on the F part. In particular a two-edge closed walk using a positive and a negative parallel orbit comes back on the *other* sheet. Merging these two into an ordinary unweighted edge loses that route. Bundling equal signs with their weights does not. This reconstructs class-level lines, not the original coordinates inside each class; to recover actual boards, keep witness masks.

Equivalently, for a P–P bundle retain total \(M=m_++m_-\) and signed difference \(\Delta=m_+-m_-\). The even part of the original adjacency acts by \(M\) on this block and the converse-odd part by \(\Delta\); use the convention of twice the contribution for diagonal loops. At F vertices the odd functions vanish. A balanced bundle is invisible on the odd part, yet can be substantial in the original multigraph.

## Exact results

| Vertices | Black orbits | Distinct endpoint buckets | Buckets with multiple orbits | P–P buckets with both signs | Largest bucket |
|---:|---:|---:|---:|---:|---:|
| 5 | 12 | 12 | 0 | 0 | 1 |
| 6 | 240 | 159 | 48 | 20 | 7 |
| 7 | 8,064 | 5,880 | 1,599 | 376 | 8 |
| 8 | 523,264 | 436,580 | 69,692 | 18,368 | 13 |

A bucket includes loops and counts distinct merged endpoints without orientation. Orbit multiplicities sum to the black-orbit total. Code fixes path \(0\to1\to\cdots\to n-1\), reads nonconsecutive pairs in lexicographic order, reverses a pair when its bit is 1, and names a class by its least mask. In this convention:

* At size 6, P vertex \(\{29,43\}\) has both a positive loop (witness mask 43) and a negative loop (265). These are two within-class loops and two between-class lines in the unmerged metagraph. The largest bucket joins \(\{42,93\}\) to \(\{92,106\}\), with split \(4+3\).
* At size 7, \(\{921,1430\}\) to \(\{1340,1429\}\) has split \(4+4\). Its 8 black orbits disappear from the converse-odd adjacency entry entirely.
* At size 8, \(\{22068,22324\}\) to \(\{58488,87289\}\) has split \(8+5\), i.e. 26 original black lines. Its endpoint classes have 659 and 653 tilings per class respectively; those are slot counts, not assumed to equal Hamiltonian counts without the automorphism correction.

## A tournament-native explanation: match the common path

Given tournaments \(T,U\) on \(n\) vertices, count bijections identifying their vertex sets such that the directed arcs on which the aligned tournaments agree are **exactly one spanning directed path**. Call the number \(a(T,U)\). Then the number of ordered pairs of complementary tilings whose classes, in order, are \(T,U\) is
\[
\frac{a(T,U)}{|\operatorname{Aut}(T)|\,|\operatorname{Aut}(U)|}.
\]
Indeed, present both tournaments along their unique common path. Away from it all arrows disagree, so the resulting tilings are bit complements. Conversely every ordered complementary tiling pair comes from an alignment. The product of automorphism groups acts on the alignments by changing identifications on the two sides; its stabilizer preserves the directed common path pointwise and is therefore trivial. For an unmerged loop \(T\cong U\), divide the ordered count by two to forget the order. Blue versus black is then detected by axis reflection of the common presentation. For two different P endpoints, count against \(U\) and \(\bar U\) separately to obtain \(m_+,m_-\); for a P loop the same two tests require division by two (for the first test this forgets the order of a genuine original loop; for the second it takes the reflection orbit of two edges between the sheets).

The common path also explains why these new bundles are not all consequences of a common permutation: a single relabeling taking both aligned tournaments to another such pair in standard path coordinates would have to preserve the directed standard path, hence be the identity. Multiple representatives require different relabelings on the two sides, modulo the explicit converse and endpoint symmetries.

There is a fast necessary alignment test. If \(u\) is the aligned counterpart of \(v\), then
\[
d_T^+(v)+d_U^+(u)=n-1+\mathbf1_{\text{path source}}(v)-\mathbf1_{\text{path sink}}(v).
\]
Each disagreeing unordered incidence contributes one to the sum, each agreed outgoing arc two, each agreed incoming arc zero. Thus enumerate a source and sink and match only the allowed score buckets first. For exactness still check the agreed arcs form the whole directed path; a disjoint directed cycle can survive the score test. The replay independently checks the size-six loop, the \(4+3\) and the \(4+4\) examples by enumerating relative vertex bijections rather than by generating tiling fibres.

The size-five simple endpoint picture is therefore exceptional among the tested sizes. Starting at six a compressed structure can keep just weighted bundles, but it needs both a total and a sheet-switch count if it is to remember the full converse geometry.
