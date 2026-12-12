# Silent tournament carrier crossovers also change the Hamilton mean

Fix a relabeling permutation π on a bounded set of m special vertices of a uniformly random labeled tournament T. Condition on the exact number k of arcs on which T and πT differ. This is a **specified-carrier conditional experiment**, not a claim about the mean under an arbitrary union of silent-edit events. Let \(\mathcal H\) count directed Hamilton paths and \(H_0=n!/2^{n-1}\) be its unconditioned mean.

For distinct special vertices i,j, let q_ij be the conditional probability that a fixed outsider sees i and j differently. Then, uniformly in feasible k for fixed m,
\[
 \frac{\mathbb E[\mathcal H\mid k,\pi]}{H_0}
 =1+\frac{n-m}{n(n-1)}
 \sum_{i\ne j\ {\rm special}}(2q_{ij}-1)+O_m(n^{-2}).
\]
Thus the first Hamilton correction is read by **one outsider sandwiched between two special vertices**, not by the marginal flip rate alone.

## Why one sandwich is the entire first-order correction

The conditioning ignores all outsider–outsider arcs. It is invariant under complementing each outsider's entire row of arcs to the special set independently, since π only permutes that row's entries. It is also invariant under reversing all internal arcs on the special set. Conditional on any outside row-complement classes and any inside reversal class, these sign choices are independent fair bits.

In a fixed path order that has no consecutive special vertices and no outsider between two specials, all cross arcs use one independent row complement each, and all other arcs are fair outsider–outsider arcs. It thus has exactly the usual Hamilton probability. A path with only one adjacent special pair also has the usual probability, by the independent inside reversal bit. A path with only one sandwich i→x→j requires opposite row values in that pair; the probability of the ordered two-arc requirement is q_ij/2, versus 1/4 ordinarily. All other arc tests still contribute their usual independent factors. A given ordered i,x,j consecutive block occurs in (n−2)! orders; summing over the n−m outsiders yields the stated coefficient.

Orders with at least two such marked adjacency events have fraction O_m(n^(−2)), including overlaps of two sandwiches (e.g. special–outside–special–outside–special). In any order only O(m) arcs use special vertices, so relative Hamilton probability is bounded by a constant depending on m, even under this conditioning. This controls the remainder without imposing a typicality assumption on the rare event.

## Four main carriers

Put α=k/n and take a compact interior range of α along the appropriate lattice parity. The coefficient of 1/n asymptotically in the normalized mean is:

| Specified carrier | Correction coefficient |
|---|---|
| transposition | 2α−2 |
| 3-cycle | 4α−6 |
| double transposition | 2α−4 |
| 4-cycle | 4(20z+4z²)/(1+6z+z²)−12, with α=(12z+4z²)/(1+6z+z²) |

For a single transposition, a row gives zero or two changed arcs and its only pair has the same disagreement bit. There cannot be two marked adjacency events with only two special vertices, so the finite-size formula in this carrier is exact: 1+2(k−n+1)/(n(n−1)). For a 3-cycle every nonunanimous row has two changed arcs and two disagreeing unordered pairs. For a double transposition, the two paired disagreement bits are charged two arcs each. Cross-pair disagreements have probability one half because the two pair signs can be complemented separately under the exact count. Internal arcs contribute only O_m(1) to k.

For a 4-cycle, give weight z per pair of changed arcs in an outsider row. The row partition function is 2+12z+2z². The total unordered-pair disagreement numerator is 40z+8z²: among the twelve two-change rows, eight have one or three ones and give three pair disagreements, and four have two adjacent ones and give four. Both alternating rows give four disagreements. The usual single-row coefficient ratio at the saddle gives the displayed expectations; equivalently apply the span-one tilted local limit to the other n−4 rows, as in [Gauss's carrier analysis](https://github.com/eliottcassidy2000/math/blob/ebca64a0e32ed2ea5c7b456af6f408bd23151101/05-knowledge/results/gauss_silent_tournament_carrier_crossover_log_shift_20261212.md). Conditioning on the finitely many possible internal masks only shifts the required row sum by O(1).

At the odd carrier crossing α≈1.492261, a transposition gives coefficient +0.985 while a 4-cycle gives −2.493. At the even crossing α≈1.684324, a 3-cycle gives +0.737 while two transpositions give −0.631. So a common silent-edit count can select either a mean surplus or a mean deficit depending on which carrier is marked. This does not change the fact that the leading Hamilton expectation is H_0, and does not settle Chan–Pak's exact spectrum.

## A triangle-count dictionary

In the same conditioned experiment, a cyclic triangle with exactly two special vertices and one outsider has probability q_ij/2: their row signs must disagree, and the inside arc direction is fair independently. Triangles with fewer special vertices retain their ordinary probability 1/4. Hence the excess mean of triangle count over binom(n,3)/4 is (n−m)/2 times the sum of q_ij−1/2 over unordered special pairs, plus a bounded internal correction. Combining the two formulas yields
\[
 \frac{E[\mathcal H\mid k,\pi]}{H_0}
 = 1 + \frac{8}{n(n-1)}\left(E[C_3\mid k,\pi]-\frac{\binom n3}{4}\right) + O_m(n^{-2}).
\]
For a transposition this triangle-to-Hamilton formula is exact at every n. No such identity is asserted for arbitrary deterministic tournaments or for higher-order corrections.
