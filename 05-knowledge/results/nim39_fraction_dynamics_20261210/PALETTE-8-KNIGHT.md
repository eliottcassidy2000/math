# Degree eight, 43 labels and a single hidden knight bit

**PROVED.** A two-bank palette in degree eight that tolerates one known noncore erasure needs four long Frobenius orbits and two specific short orbits. A character argument rules out the two-long-orbit survivor without enumerating pairs. Even the full alphabet cannot tolerate two arbitrary noncore erasures in any degree divisible by four.

**FINITE-EXACT.** In one fixed normal basis there are 168 optimal 43-label sets. Encode the eight Frobenius rotations of a label as the eight rows of a binary board. The ordinary four-line scan distinguishes **34, 36 or 38** labels, depending on the palette. One suitably chosen edge XOR on *any* closed knight tour separates all 43. With only 39 labels the best worst-case partial decoder after one erasure covers exactly 240 of the 256 digits.

These are different uses of 39. The [four-line rank 39](../chess_four_line_rank39_knight_probes_20261204/README.md) counts independent binary readings on **arbitrary** boards. The [palette lower bound](../../../research/frobenius_degree_eight_robust_swapped_palette_exact_43_20261214.md) concerns **labels** in an erasure code. The [modulo-39 fraction heaps](CHESS-CLOCK-NIM.md) use 39 as a modulus. Neither bit rank nor heap size proves a palette bound.

## The obstruction at two long orbits

Use a normal basis of $\mathbb F_{256}$, so addition is XOR and Frobenius $R$ rotates eight bits. The decimal label of an orbit is its smallest mask. For two swapped banks a digit $a$ receives two nonzero labels adding to $a$, and the pair at $Ra$ is obtained by rotating and swapping. The [fixed-field test](../../../research/frobenius_equivariant_marked_bank_obstruction_and_exact_palettes_20261214.md) requires restricted sum coverage in degrees 2, 4 and 8, with the degree-one trace supplied by the protected core $\{85,170,255\}$. Once a label is lost, equivariance precludes its whole orbit. The decoder can be chosen again after the known loss.

There are three length-four orbits $17,51,119$ and thirty length-eight orbits. Inside $\mathbb F_{16}$ each mask repeats a four-bit word twice. The core has even four-bit weight. The only odd-weight orbits in this subfield are 17 and 119. Both must be present to retain odd-weight targets after any one noncore erasure. This argument also proves that for **every degree divisible by four**, two losses can destroy the decoder even with a full alphabet. Apply it in the intrinsic degree-four subfield, where parity in a normal basis is the absolute trace, and delete one label in each odd-trace orbit.

**Lemma.** Even with all nonzero degree-four subfield labels, two length-eight orbits cannot cover the field by sums of pairs.

Write a word as $(u,v)$ with four-bit halves and put $p(u,v)=u+v$. Its kernel $D$ is the repeated-word subfield. The induced action on $p$ is four-bit rotation, and $x+R^4x$ repeats $p(x)$ in both halves. Suppose the union $Y$ of the two long orbits succeeds. Put $U=p(Y)$, of size at most eight. Every nonzero fiber outside $U$ needs all sixteen elements supplied by unordered pairs from $Y$. If $|U|\le7$, this needs at least 128 pairs, exceeding $\binom{16}2=120$.

Consequently $|U|=8$, each fiber has exactly two labels from $Y$, and those labels are exchanged by $R^4$. Eight same-fiber pairs leave exactly 112 pairs for the seven uncovered nonzero fibers. No sum of two distinct members of $U$ can belong to $U$. Hence for each $u\in U$, $u+U$ is the complement of $U$. This complement is a subgroup since $(u+U)+(u+U)=U+U$ is contained in it. The only rotation-invariant hyperplane in four bits is even parity, because its defining nonzero binary functional must be fixed by rotation. So $U$ is the odd half.

Translate $Y$ by one of its members into the seven-dimensional even-weight space $H$. The eight same-fiber pairs give precisely the eight repeated odd words, each once. Therefore the unordered distinct pair sums of the translated set give **every element of $H\setminus K$ exactly once**, where $K$ is the order-eight subgroup of repeated even words.

Choose a linear projection $\pi:H\to K$ restricting to the identity on $K$, and let $n_z$ count translated points with projection $z$. Every nontrivial sign character $\chi$ of $K$ satisfies
$$
 \left(\sum_z n_z\chi(z)\right)^2
 =16+2\sum_{h\in H\setminus K}\chi(\pi h)=16.
$$
The character sums on both $H$ and $K$ vanish. Inversion at zero gives $8n_0=16+4(\pm1\pm1\pm1\pm1\pm1\pm1\pm1)$, impossible modulo eight. This proves the lemma.

A survivor with fewer than two long orbits could be enlarged to two, so one-erasure protection needs at least four before deletion. This proves $3+2\cdot4+4\cdot8=43$ as a lower bound directly. The [attaining example](../../../research/frobenius_degree_eight_robust_swapped_palette_exact_43_20261214.md) uses the four long representatives $19,31,61,127$. Every optimum uses the same short representatives $17,119$.

## Exactly what 39 can still do

There are **two** orbit profiles of size 39. With just one short orbit its erasure leaves only the core in the subfield, so that profile fails full protection immediately. With three short orbits a long erasure invokes the lemma. This distinction matters for partial success.

Require full coverage before loss. After a loss count the maximum number of digits on a rotation-stable domain admitting one equivariant partial decoder. If $S$ is the surviving union of orbits, the score is
$$
 |(S+S)\setminus D|+|(S\cap D)+(S\cap D)|.
$$
The core covers the smaller fields, and for each remaining admissible orbit a pair at one representative propagates consistently around the orbit. The score charges a failed digit even if an unrestricted pair exists but violates the fixed-field condition.

**FINITE-EXACT.** Maximize the minimum over noncore losses. The score vector follows the listed noncore orbits in order.

| short, long | best guarantee | sets attaining it | example | scores |
|---|---:|---:|---|---|
| 1, 4 | 240 | 48 | 17, 1, 21, 23, 39 | 244, 240, 240, 256, 240 |
| 3, 3 | 208 | 64 | 17, 51, 119, 1, 7, 23 | 248, 256, 248, 208, 208, 216 |

The second profile protects the subfield after every loss. It pays for that guarantee with fewer options outside the subfield.

## The board that records a Frobenius orbit

For even $n$ and an $n$-bit word $x$, set $C(x)_{ij}=x_{j-i\bmod n}$. This records the ordered rotations as rows, preserving XOR. Scan ordinary rows, columns and both diagonal families, with no wraparound of the measured lines. Exactly
$$
 k=\left\lfloor\frac{n-2}{4}\right\rfloor
$$
bits are hidden. A basis of the kernel on words is
$$
 h_j=e_{2j}+e_{n-2j},\qquad 1\le j\le k.
$$

Indeed a difference diagonal at offset $d$ reads $(n-|d|)x_{d\bmod n}$ modulo two. This gives all odd coordinates. The sum diagonal at zero reads $x_0$. Subtracting the sum diagonals at $2j$ and $2j-2$ up through $2j<n$ gives $x_{2j}+x_{-2j}$. The remaining diagonals impose nothing further, by half-turn symmetry of the surviving words. The row parity kills the possible even self-opposite offset $n/2$. These conditions also suffice. In particular two successive **rotation** frames recover the whole word, because a one-place rotation sends the kernel to odd offsets. The [Rule 90 frame law](CHESS-CLOCK-GHOSTS.md) concerns a different operator.

**Knight completion theorem.** Suppose the line readings are available and a fixed closed knight tour is given. For $0\le r<4n$, the minimum number of distinct edge XORs needed to recover every circulant board after any $r$ probe losses is $(r+1)k$. If $k>0$ and $r\ge4n$, no such set works.

Each $C(h_j)$ occupies $2n$ cells, entirely of one checkerboard color. These supports are disjoint. Every knight edge has exactly one endpoint of that color, so on the hidden space the edge reads at most one coefficient. Exactly $4n$ tour edges read each coefficient since every occupied cell has two incident edges. Selecting $r+1$ per coefficient is necessary and sufficient. This model takes the parities as input and recovers the board. In the [63-probe theorem](KNIGHT.md) the tour and one anchor must instead produce those parities on arbitrary boards.

At $n=8$ the sole nonzero hidden word is $h=68$, supported on offsets 2 and 6. Its board lies in the 25-dimensional ghost space of the rank-39 scan. It is monochromatic and has no induced knight edge. Yet exactly 32 edges of **every** closed tour distinguish it from zero. On the [recorded tour](../chess_four_line_rank39_knight_probes_20261204/README.md), edge $8\to2$ reads $x_7+x_2$. The masks 17 and 85 are both mandatory at the palette optimum and differ by 68. Thus one edge is also necessary at the optimum, even if the board is promised to come from the palette.

## All optimal palettes and their two complementary readings

**FINITE-EXACT.** Of the $\binom{30}3$ long triples, 576 pass with both mandatory short orbits. Retain four-sets whose every triple passes and test the two short deletions. This gives 168 sets in one fixed normal basis, without quotienting by basis changes. Every set has two long orbits projecting under $p$ to the four singletons and two projecting to their four complements. In particular every long label has odd weight. Its $8\times8$ circulant is invertible over $\mathbb F_2$, since the corresponding cyclic convolution polynomial is a unit modulo $z^8+1=(z+1)^8$ exactly at odd weight.

| distinct scan outputs | optimal sets | example long representatives |
|---:|---:|---|
| 34 | 40 | 1, 7, 11, 21 |
| 36 | 88 | 19, 31, 61, 127 |
| 38 | 40 | 1, 7, 55, 91 |

**Why only these three numbers?** For a nonzero shift $d$ write $c(d)$ for the number of unordered label pairs differing by $d$. The line reading has $43-c(68)$ distinct outputs because the only ambiguity is a binary pair. Cross pairs between short or core labels and long labels cannot differ by a repeated word. For the eleven labels of the core and two short orbits, each repeated odd word occurs exactly three times as a pair difference. Indeed each of the three core words translates to one of the eight odd words.

Over each projected odd word $v$, the four long labels consist of two pairs whose members differ by the repeated $v$. The two within-pair differences therefore contribute two copies of each repeated odd word across the fibers. Of the four cross differences in one fiber, two equal some repeated word $d$ and two equal $d$ plus the repeated $v$. Exactly one of these two repeated words has an odd half. Thus the eight fibers supply sixteen further odd-half differences in doubled copies. Rotation makes the multiplicity constant on singletons and on their complements. Since $68$ repeats a singleton and $187$ repeats its complement,
$$
 c(68),c(187)\in\{5,7,9\},\qquad c(68)+c(187)=14.
$$
The first assertion follows because each starts at $3+2$, receives an even increment and the two increments sum to four.

Change the normal basis by the commuting unit $U=1+R+R^2$. More explicitly use $U^{-1}x$ for the new coordinates of an old word $x$. The new hidden difference in old coordinates is $U(68)=221$, a rotation of 187. The two numbers of distinct scan outputs therefore **sum to 72**. This involution on counts explains the equal frequencies of 34 and 38. No such frame on an optimal palette reaches 39 distinct outputs.

## Reproduction

From the repository root run

```sh
python3 05-knowledge/results/nim39_fraction_dynamics_20261210/palette_8_knight.py
```

The [standard-library checker](palette_8_knight.py) exhausts both size-39 profiles and all possible size-43 optima under the proved short-orbit constraint. It constructs the physical line readings for all 256 words and checks a specific closed tour and XOR witness. The general knight proof is conditional only on being given a closed tour. Palette erasures and lost knight probes are separate experiments.
