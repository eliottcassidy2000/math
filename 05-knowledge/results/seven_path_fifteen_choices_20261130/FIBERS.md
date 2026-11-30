# Three cycles, twenty-one closing tilings and fifty-five presentations

**FINITE-EXACT.** There are four ordinary seven-vertex classes with 55 Hamiltonian paths. All four are rigid. They split into two converse pairs, distinguished by whether two or three Hamiltonian cycles pass through the class. The same split predicts which cores support one-vertex extensions with 111, 167 and 169 paths.

| Ordinary path count | Hamilton cycles up to rotation | Closed path presentations | Open path presentations | Canonical representatives |
|---:|---:|---:|---:|---|
| 55 | 3 | 21 | 34 | 525568 and 65794 |
| 55 | 2 | 14 | 41 | 541349 and 532625 |

For a witness in the first row, the outgoing neighbours of vertices 0 through 6 are respectively
\[
 \{2\},\ \{0,6\},\ \{1,4\},\ \{0,1,2\},\ \{0,1,3\},\ \{0,1,2,3,4\},\ \{0,2,3,4,5\}.
\]
Its three cycles starting at zero are $0216543$, $0241653$ and $0243165$, each returning to zero. Thus 1 is the automorphism order, 3 the cycle count, 21 the number of cuts of these cycles giving different tilings, and 55 the total number of tilings. The complement of the closing sector has Fibonacci size 34. This class is chiral, so merging it with its converse gives **110** total tilings and **42** closed ones.

The seventh constraint decides whether the prescribed path closes. Among the 456 ordinary classes of order seven, **35** have exactly 7 closing presentations and **27** have exactly 21. After the converse merge, exactly **nine** nodes still have 7 closed tilings and exactly **three** have 21. The three have total masses 27, 33 and 67. These odd closing counts can only come from self-converse classes because the closed mass doubles on a chiral pair. The older all-order theorem says that neither number can be an entire ordinary presentation fiber. Its converse pair, when distinct, has twice the odd ordinary mass, which preserves the exclusion at every unhalved merged node. [THM-4812, all-order forbidden presentation fibers](../../../01-canon/theorems/THM-4812-presentation-fibres-7-and-21-are-absent-at-every-order-orbit-product-lemma-vertex-transitive-lemma-closed-window.md)

## A closing residue decodes the symmetry group

**PROVED.** Let $T$ be a tournament on an odd prime $p$ of vertices. Let $b(T)$ be the number of path presentations in its ordinary fiber whose last vertex beats the first. Then $p$ divides $b(T)$ exactly when $T$ is vertex-intransitive. If $r$ is the least positive residue of $b(T)$ and the residue is nonzero, then
\[
                      |\mathrm{Aut}(T)|=\frac{p(p-1)}{2r}.
\]
Over all tournaments of this order the full residue set is
\[
       \{0\}\ \cup\ \left\{\frac{p-1}{2d}:d\text{ an odd divisor of }(p-1)/2\right\}.
\]
At $p=7$ the only nonzero cases are the carousel with $b=17$, $H=175$, automorphism order 7, and the Paley tournament with $b=8$, $H=189$, automorphism order 21. At $p=11,23,61$ the full residue sets are respectively $\{0,1,5\}$, $\{0,1,11\}$ and $\{0,2,6,10,30\}$.

**Proof.** Write $C$ for the number of Hamilton cycles up to rotation and $a=|\mathrm{Aut}(T)|$. Every rotation of a cut cycle is an ordered path. The automorphism group acts freely on ordered spanning lists, so $b=pC/a$. If $p$ does not divide $a$, the integrality of $b$ forces $p\mid b$. By Cauchy's theorem, $p\mid a$ is equivalent to the presence of a $p$-cycle and hence to vertex transitivity, using orbit-stabilizer for the converse. [THM-4729, closed and open tilings](../../../01-canon/theorems/THM-4729-closed-and-open-tilings-hamiltonian-cycle-bipartition-of-the-metagraph-lines-and-the-forced-arrangement.md)

In the transitive case choose cyclic coordinates for that $p$-cycle. On the set of Hamilton cycles it fixes precisely the constant-step cycles: an equivariant successor map has the form $x\mapsto x+s$, and exactly one of $s,-s$ is allowed for every opposite nonzero pair. Thus $C\equiv(p-1)/2\bmod p$. The prime-degree group theorem puts the permutation group inside the affine group, since preserving orientation excludes double transitivity. In detail, its solvable primitive action admits a regular abelian minimal normal subgroup of prime order. Its normalizer is affine and its Sylow $p$-group is exactly the translations chosen above. The multiplier subgroup of order $d=a/p$ acts freely on the $(p-1)/2$ allowed steps. Also $d$ is odd since an involution of a tournament would interchange the ends of some arc. Now $b=C/d$, and $(p-1)/(2d)$ is an integer between 1 and $p-1$, giving the claimed residue. [Müller, *Permutation groups of prime degree*](https://arxiv.org/abs/math/0310200)

For attainability, fix the subgroup of order $d$ in the multiplicative group of the prime field. Its cosets form a cycle of length $2m$, where $m=(p-1)/(2d)$, using multiplication by a primitive generator. Take $m$ consecutive cosets as the allowed step set. Since $d$ is odd, negation shifts the cycle by $m$, so this is a tournament. The consecutive half has trivial shift stabilizer in the quotient, giving precisely $d$ multipliers. The prime-degree argument above rules out further automorphisms. The transitive linear order gives residue zero.

This decoder applies unchanged to the unhalved **merged** metagraph. Every circulant tournament is self-converse by $x\mapsto-x$ in its cyclic coordinates. Non-self-converse pairs therefore have closing counts divisible by $p$ on both sides. There is also a direct meaning for the residue $r$ in a transitive class: it counts exactly the rotation-fixed closed presentations. Quotienting the $(p-1)/2$ constant-step cycles by the multiplier action of size $d$ gives these $r$ presentations, and translations identify all cut points on each. Every one is fixed by reflection-converse as well. All other closed presentations come in orbits of $p$ when the cut is rotated. Thus the exceptional residue measures a concrete subset of the blue tilings.

## The first prime sites for 7, 21 and the four triangular Fibonacci values

**PROVED.** For every admissible positive residue $r$, the number of ordinary tournament classes at prime order $p$ with closing mass congruent to $r$ depends only on $r$. Its exact value is
\[
                  N(r)=\frac1{2r}
                    \sum_{\substack{e\mid r\\ e\ {\rm odd}}}
                      \mu(e)2^{r/e}.
\]
The same count applies to merged nodes. Indeed write $m=(p-1)/2$, $d=m/r$. In fixed cyclic coordinates, precisely $2^{m/d}$ selectors are invariant by the unique multiplicative subgroup of odd order $d$. There are $m/d$ opposite pairs of its cosets. The full multiplier stabilizer has odd order, so Möbius inversion on the odd multiples $de$ gives the numerator. Two selectors give isomorphic tournaments exactly when a multiplier maps one to the other. An isomorphism must conjugate their unique Sylow $p$ translation subgroups and hence is affine; translations preserve every selector. The multiplier orbit therefore has size $(p-1)/d=2r$.

The least prime order that sees both 7 and 21 as closing residues is **43**. Indeed a residue 21 needs $p\ge43$, and $m=21$ supplies all of $1,3,7,21$. Exactly 9 classes at this order have closing residue 7 and exactly 49,929 have closing residue 21. The least prime order that sees **all four** residues $1,3,21,55$ is
\[
                     2311=1+2\cdot3\cdot5\cdot7\cdot11 .
\]
Every admissible $r$ divides $m$, hence $1155=\mathrm{lcm}(3,21,55)$ divides $m$. The candidate $2\cdot1155+1$ is prime by trial division through 47. Its $m$ is odd, so every divisor of 1155 occurs. In particular $N(55)=(2^{55}-2^{11}-2^5+2)/110=327534518354199$ merged nodes have closing residue 55 here. These are congruences of closed subfibers; they put no full fiber at a forbidden count.

## The two extensions of the integer 55

**PROVED using the earlier finite strong-core inventory.** The two order-seven classes with 14 closing presentations each admit all three one-vertex target heights $111,167,169$. The two classes with 21 closing presentations each admit none of them, even with arbitrary exterior singleton padding. To see this, count cycles in the two published branch-ready witnesses. Each has exactly two. The other converse pair consists of the two golden constructions in that inventory. Thus, among strong cores of height 55, the single closing-edge statistic decides all three continuation questions. The result depends on fixing the scalar height 55 before applying the statistic. [Complete 55 and 105 branch classification, P2](../chanpak_55_105_golden_20261110/targets/PROOF.md)

**PROVED.** Every ordinary tournament of height 55, at every order, is rigid and chiral. Its node therefore has 110 tilings after the unhalved converse merge. The strong components other than singletons consist either of one of the four strong order-seven realizers of 55 or of the unique strong 5- and 11-path realizers, of orders four and five respectively. All six of these components are rigid. In the first alternative the central active component is chiral, and in the second the ordered list of two different active sizes cannot equal its reversal. Ordered strong components cannot be permuted by an automorphism. This also divides the known ordinary class series by two when counting merged classes of that height:
\[
      \frac{2z^7}{(1-z)^2}+\frac{z^9}{(1-z)^3}.
\]
Only the two merged classes at order seven have any closing tilings at all, since every larger example is reducible. [Ordinary series and inventories](../chanpak_55_105_golden_20261110/targets/PROOF.md)

**FINITE-EXACT through order 14.** No unhalved merged node has exactly 55 tilings in this range. At larger orders this remains an open possibility for an ordinary height strictly larger than 55. Indeed a node of odd merged mass must be self-converse. Write $q=H/|\mathrm{Aut}|$; its factors over ordered strong components multiply. In a self-converse component list, every noncentral factor occurs with a mate of the same $q$. Since 55 is squarefree and exceeds one, a putative merged fiber of 55 requires a central self-converse strong component of ordinary fiber 55. Classes through nine are in the archived complete census. At ten and eleven every strong example of height 55 is already excluded by the strong path minimum. We therefore tested the remaining nonrigid self-converse strong charts as follows.

A self-converse tournament admits an involutory anti-automorphism by Cauchy's theorem in its order-$2a$ extended group, since $a$ is odd. Such an involution has at most one fixed vertex. Normalize the five pairs at orders 10 and 11 by directing the first of each pair to the second. Each unordered pair of pairs leaves two independent bits; all twenty are enumerated. At eleven the extra vertex has one bit per pair. Permute the pairs so the extra vertex beats the first member of precisely the first $j$ pairs and run $j=0,ldots,5$. Sort first-member scores weakly within each of the one or two root-contact groups. Tied orderings may represent the same class; every eligible class occurs. The program counts exact automorphisms by row-consistent recursion, pruned by outdegree and the multiset of outneighbour degrees, then counts paths by subsets for the cases meeting the strong minimum. [Busch floor as used in THM-4744](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md)

| Order | Sorted strong charts | Nonrigid | After $55\lvert\mathrm{Aut}\rvert\ge H_{min}$ | Hits |
|---:|---:|---:|---:|---:|
| 10 | 41,782 | 420 | 420 | 0 |
| 11 | 659,650 | 9,994 | 1,182 | 0 |

At orders 12 through 14 the strong minimum makes every putative strong example nonrigid. We accelerate the complete enumeration by retaining one prime-order automorphism. For any prime $p$ dividing the odd automorphism order, conjugation by the reversing involution $\tau$ fixes some Sylow $p$-subgroup because the Sylow set has odd cardinality. On the elementary abelian order-$p$ elements together with the identity in the center of that subgroup, $\tau$ has an eigenline, since its minimal polynomial divides $(x-1)(x+1)$ over $\mathbb F_p$. Consequently one can choose an order-$p$ automorphism $g$ with $\tau g\tau=g^{\epsilon}$ for $\epsilon=\pm1$.

Let $r$ be its number of $p$-cycles and $b=n-rp$ the number of fixed vertices. On the $p$-cycles $\tau$ can exchange a pair of cycles or preserve one. On a preserved cycle an involution of sign $+1$ would fix the whole cycle, so is impossible. For sign $-1$ one vertex is fixed. At most one cycle is preserved, since $\tau$ has at most one fixed vertex overall. Thus $r\bmod2 + b\bmod2\le1$ (the sum of the two parity indicators), with only sign $-1$ allowed when $r$ is odd. This forces even $r$ in even order. Up to relabelling, choose coordinates where $g$ adds one on each cycle, $\tau$ sends $x$ to $\epsilon x$ in its partner cycle, and $\tau$ pairs the remaining $g$-fixed vertices consecutively. The shifts on exchanged cycles can be normalized to zero by choosing origins, as can the shift on the one preserved cycle by putting its fixed vertex at zero.

There are now just two choices per unoriented edge orbit of the combined permutations, with $g$ preserving and $\tau$ reversing the arrow. Normalize the direction between paired $g$-fixed labels by swapping their names. Sort the first members of these pairs by score. Each possible tournament is retained by at least one of these charts. As above, compute its full automorphism group order before testing its path count. The 32-bit signed path tables suffice through fourteen: the orders with prescribed orientation on each of the disjoint consecutive pairs of positions comprise at most $n!/2^{\lfloor n/2\rfloor}$ lists, below $2^{31}$ throughout the search. The candidate cutoff therefore uses the full order, even if the chosen $g$ generates only a proper subgroup.

| Order | Prime-action types | Sorted strong charts including repeats | After $55\lvert\mathrm{Aut}\rvert\ge H_{\min}$ | Hits |
|---:|---:|---:|---:|---:|
| 12 | 6 | 41,608 | 8,920 | 0 |
| 13 | 12 | 2,198,652 | 12,734 | 0 |
| 14 | 8 | 2,201,680 | 15,224 | 0 |

Thus if a merged node has exactly 55 tilings at some larger order, stripping its exterior paired components gives a self-converse, nonrigid strong core on at least fifteen vertices. The proof leaves existence above this cutoff open.

Reproduce the seven-vertex counts with `python3 FIBERS.py`. Canonical bit strings list upper pairs in lexicographic order from most to least significant bit, with a one meaning the lower label beats the higher. The [complete class data through nine](../../../04-computation/experiments/tiling_line_metagraph_n9_20261020.cpp) also include the closed sector directly. Reproduce orders 10 through 14 with `c++ -std=c++17 -O3 FIBERS-sc.cpp -o /tmp/sc55 && /tmp/sc55`.
