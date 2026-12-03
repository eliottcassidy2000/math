# Five-site modules, converse, and the MRB factor

## The ratio gives an exact recursion on tournaments

The ratio in the question counts self-converse isomorphism classes per unordered pair of distinct converse classes. It is 8/2 at five vertices, its unique global maximum wherever the denominator is positive. The [earlier proof by folding an anti-involution, §1](../five_thresholds_hoffman_singleton_20261124/README.md) establishes globality. The independent counts also agree with [McKay's tables](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html).

**PROVED.** Take the twelve isomorphism classes at order five as an alphabet. Concatenate any word by giving every inter-block arc the forward orientation. This gives distinct ordinary tournament classes for distinct words: the strong components are canonically ordered, and cutting at cumulative sizes 5, 10, … recovers the original blocks, even those with several components. Converse reverses the word and converses each letter. For a word of length \(2m+e\), \(e\in\{0,1\}\), let \(d\) count the mirrored pairs failing the converse test, plus one if an unpaired center fails it. The exact generating polynomial is
\[
                   \sum_W z^{d(W)}=(12+132z)^m(8+4z)^e.
\]
Each pair has 12 compatible and 132 incompatible assignments. At a center 8 letters work and 4 fail. Exactly \(12^m8^e\) words are self-converse. One may adjoin an arbitrary outer five-vertex block together with its converse at the other end; this preserves the *integer* defect at every depth. A free center chooses its initial defect. Hamiltonian paths visit the blocks consecutively, so their count multiplies under concatenation. Replacing the center by its converse preserves that count even when it changes the word. At height 3 there are three five-vertex classes: one is self-converse and the other two form a converse pair. This refines the [strong-component reversal grammar](../a000568_fourier_metagraph_spectrum_20261202/README.md). Of the 1,728 three-block words the counts at defects 0, 1, 2 are 96, 1,104, 528.

## Carrying a five-cycle as a marked automorphism

At every eligible prime the construction in [the operand fibres](OPERANDS.md) gives a five-point orbit and an actual automorphism of the regular five-vertex tournament. Mark that permutation and the orbit. Its trace distinguishes 11 and 211. This also explains which larger ordinary tournaments can carry the local mark without adding arcs that break the cycling action.

**PROVED.** Consider an automorphism which is one 5-cycle and fixes all \(r\) other vertices. On the support there are four possible circulant orientations with a chosen generator: choose one step in each of \(\{1,-1\},\{2,-2\}\). The four choices are permuted simply transitively by multiplication by the units modulo five. All give an isomorphic regular tournament. Every outside vertex sees all five vertices in one direction. It therefore supplies exactly one binary color. Conversely every binary vertex-colored tournament on the \(r\) outsiders extends in this way. Isomorphism with the cyclic subgroup marked allows all four scalars on the support. With the generator marked it only allows translations there. Thus if \(c_r\) counts binary vertex-colored tournament classes, the two counts are \(c_r\) and \(4c_r\), respectively. These formulas hold for every \(r\ge0\) with the indicated support marked.

Each five-cycle support is a strongly connected module. Distinct such supports of equal size are disjoint: if they overlap properly, take a vertex in each difference. The two module conditions force a uniform direction between the intersection and the rest of the first module, contradicting strong connectivity. More explicitly, orient the arc between the two chosen vertices from the first to the second, reversing the naming if needed. Every vertex of the first module then points to the second vertex and every vertex of its difference points to the entire intersection. Consequently at orders below ten the support is unique whenever present. On the support the regular tournament has automorphism group of order five: fixing one vertex fixes its two outneighbors individually, by their mutual arc, and similarly its two inneighbors. Therefore the subgroup is also unique. At size ten two copies joined by all forward arcs already have two distinct supports.

For the unmarked construction, converse acts by reversing the outside tournament and complementing both colors. This makes a self-converse example impossible with odd \(r\) and a unique support. For even \(r\) the exact counts are determined by this involution on the small colored quotient.

| Tournament size | All ordinary classes | Self-converse among all | With one 5-cycle automorphism fixing the rest | Self-converse among these | With its generator marked |
|---:|---:|---:|---:|---:|---:|
| 7 | 456 | 88 | 4 | 2 | 16 |
| 8 | 6,880 | 176 | 12 | 0 | 48 |
| 9 | 191,536 | 2,752 | 48 | 8 | 192 |

At order ten the overlap bound becomes sharp. Two supports must form an ordinal sum of two regular five-site tournaments. This is one unmarked class, with two inequivalent choices of support, and it is self-converse by exchanging the blocks. Every other supported class has a unique support and five outsiders, so none of these is self-converse. Burnside gives \(c_5=(32768+20\cdot128+24\cdot8)/120=296\): only the identity, a single 3-cycle or a single 5-cycle can fix an oriented and binary-colored tournament on five sites. The fixed counts include the choices of color on every vertex orbit. There are therefore 295 unmarked classes with a five-cycle fixing the rest, exactly one self-converse.

The count \(c_r=4,12,48\) for \(r=2,3,4\) is reproduced by relabeling every binary-colored outside tournament. A second check streams every ordinary representative at the three orders, detects the support directly and tests isomorphism to converse. See [McKay's tournament census](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html).

## The factorial specified in the question

Put \(a_n=\pi^{n/2}/(n-2)!\) for integers \(n\ge2\). Then \(a_{n+1}/a_n=\sqrt\pi/(n-1)\). This sequence has its unique maximum at **three**. Moreover
\[
        \frac{a_3 a_{n+1}}{a_2 a_{n+2}}=n,\qquad
 C_{\rm MRB}=\sum_{n\ge1}(-1)^n
 \left[\left(\frac{a_3 a_{n+1}}{a_2 a_{n+2}}\right)^{1/n}-1\right].
\]
This gives the actual MRB summands, with convergence by the alternating test past the third term. The normalization cancels any common factor and any exponential scaling \(a_n\mapsto c t^n a_n\) for positive \(c,t\). With the unit-ball denominator \(\Gamma(n/2+1)\), the maximizing dimension is **five**. In the MRB grouping into consecutive odd-even pairs, the largest downward correction is **5 to 6**. These last two facts, with their different normalization and pairing, are proved in [the earlier threshold analysis, §2](../five_thresholds_hoffman_singleton_20261124/README.md). The factorial identity reconstructs Burns's cube side at each index. [Burns's geometric interpretation](https://marvinrayburns.com/ThegeometryV11.pdf)

The Bessel kernel in [the prime proof](PRIME.md) uses the separate Mellin factor \(\Gamma(s)^2\) forced by the signature of the quintic field. The sign estimate there uses its actual Euler coefficients. The MRB and tournament identities specify independently where their respective cancellations occur.

Run `python3 -B -O verify_operands.py` for the finite checks and see the census instructions in the [index](README.md).
