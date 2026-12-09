# Guarded ternary slots, two real clocks, and the limit of the ten-node report

The common construction is a reversible code with a marked fixed digit. It yields an actual self-similar Collatz subspace, an explicit decimal/Collatz clock overlap and an exact limit on the order-five tournament quotient. This continues the [998001 complement lift](decimal_998001_complement_lift_and_digit_cubes_20261209.md), [two 20s on 64 tilings](radix9_64_two_twenty_reports_aliquot_metagraph_20261209.md), [20/11/41 aliquot sign](aliquot_period20_mathieu_hexads_signed_mod19_20261209.md), [Ferrers golden-norm theorem](zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), and [bidirectional rehearsal at 65](squaresum_prime_ports_ferrers_65_20261209.md). [Replay](../../04-computation/guarded_ternary_decimal_metagraph_collatz_replay_20261209.js).

## 1. The fixed digit and the bit that cannot be forgotten

For \(N=\prod_i p_i^{e_i}\), a marked factor pair \(d,N/d\) is a box of exponent choices \(0\le j_i\le e_i\). Side exchange is \(j_i\mapsto e_i-j_i\). On a column with \(e_i=2\), encode \(0,1,2\) by \(00,01,10\) and put a zero after every pair. Consecutive selected Fibonacci weights never occur, and the coding is reversible because the block origin and each pair are retained. The fixed digit \(1\) is the block \(010\). Appending an exponent-two prime and choosing its center multiplies **both** factors by that prime; at the coding level it embeds the old product box as a central slice. This is a literal equivariant embedding with a left inverse, dropping that column. It is not the ordinary Zeckendorf representation of the factor's numeric value; see [Zeckendorf arithmetic](https://arxiv.org/abs/1207.4497) for the normalization problem.

The arithmetical side exchange on a pair \((x,y)\in\mathbb F_2^2\) is
\[
 (x,y)\longmapsto(x+1+y,y).
\]
It interchanges \(00,10\), fixes \(01\), and in the full bit square fixes the forbidden \(11\) too. In particular it is **not** all-bit complement or a Hamming isometry. Recode the center as \(00\) if a geometric coordinate swap is wanted, but do not change the interpretation of the given clock slots.

A precise reciprocity test explains which mark has to be retained. Remove the common part \(g=\gcd(d,N/d)\), leaving coprime \(L=d/g,\ R=N/(dg)\). Factor exponents in those two legs are the nonzero values \(|e_i-2j_i|\), with sign indicating which side holds them. For distinct odd primes, quadratic reciprocity exchanges the legs with sign \((-1)^{\alpha\beta}\), where \(\alpha,\beta\) count modulo 2 the \(p_i\equiv3\bmod4\) with **odd** \(e_i\) assigned to the respective leg. This follows from the [Jacobi reciprocity law](relational_circuit_reciprocity_6_12_24_20261209.md) and the congruences of the two products modulo 4. Every exponent-two column is sign-neutral, including the two extreme choices, as its residual exponent is even. Thus a pure ternary box carries an exact exchange symmetry but cannot itself store a nontrivial reciprocity sign. The repair is to keep the odd-exponent parity marks while freely inserting neutral centers. The sign is unchanged by every such embedding.

A second, actual quadratic symbol governs the **golden norm** register. For \(p\ne5\), splitting in \(\mathbb Q(\sqrt5)\) is governed by \((5/p)=(p/5)\), with \(2\) inert as well. At a split exponent-two prime the marked factors have three choices; at an inert exponent-two prime only the center survives. This is not unitary divisors of the ordinary integer: it is the prime-ideal allocation in the golden norm. The old seed theorem makes the difference visible:

| norm magnitude \(N\) | \(\sigma(N)\) | ordinary aliquot sum | golden seeds \((n,B(n))\) of norm \(-N\) |
|---:|---:|---:|---|
| \(20=2^2\cdot5\) | 42 | 22 | \((22,14)\) |
| \(220=2^2\cdot5\cdot11\) | 504 | 284 | \((268,166),(362,224)\) |
| \(820=2^2\cdot5\cdot41\) | 1764 | 944 | \((818,506),(1158,716)\) |
| \(998001=3^6\cdot37^2\) | 1537851 | 539850 | \((986013,609390)\) |

Primes 3 and 37 are inert and 11 and 41 split. In particular the ordinary Ferrers box for 998001 has \(7\cdot3=21\) slots, but its golden norm box has only the central choice \((3,1)\). Its seed comes explicitly from \(-999\varphi^{-15}=986013-609390\varphi\); the embedding has \(\varphi^{-2}<999\varphi^{-15}<1\), the negative-norm seed strip. The split fork at 220 and 820 survives despite the two integers having the same exponent shape. The distinct aliquot outcomes are not predicted merely by the count of golden seeds.

## 2. 64, 27, ten, and the real lower bound for a marked exchange

Use the usual order-five path chart with chords \(13,14,15,24,25,35\) and merged tournament node \(M(x)\) modulo relabeling and converse. Six bits make 64 raw tilings. Pair them off in three ordered groups, and on each allow only the three guarded states. This leaves 27 tilings. The **sorted ternary multiset** has ten possible reports, but is a different ten from the real merged tournament nodes. In the unrestricted pairing there are twenty sorted four-symbol multisets. Under the guarded side exchange above, the forbidden state is fixed; consequently the full four-symbol report has six fixed multisets and 13 orbits, while the guarded report has two fixed multisets and six orbits. The old all-bit-complement four-symbol report has ten orbits instead. These are different operations, not inconsistent counts.

Here is the exact finite test of what the discard costs. Allow all 15 coordinate pairings, all possible forbidden codes per pair (\(4^3\)), and all eight within-pair orientations when assigning the axes. For each of the 960 distinct guarded cubes, count which real nodes the 27 tilings hit. The histogram for hitting \(6,7,8,9,10\) nodes is \(32,235,303,228,162\). Thus there are 162 embeddings retaining access to all ten real nodes. But among those and all orientations, the minimum number of joint labels (sorted guarded digits, real node) is **15**; sorting to ten cannot reproduce the actual ten.

There is an independent optimal repair for following the Ferrers side exchange \(S\) on the real nodes. The least exact state space refining \(M\) for this one involution is the ordered pair \((M(x),M(Sx))\): it is necessary because the next node is a required observation, and sufficient because the pair swaps. Across all faithful guarded cubes and axis assignments, the minimum is **15** such ordered states, with four original nodes needing a split in a minimizing example. It is a different 15 from the sorted-multiset overlap. If the goal is instead the strongest center-plane embedding (fixing one digit at 1), each plane has nine microstates. The largest possible minimum coverage of the three planes is **seven real nodes per plane**; among charts achieving that coverage the involution repair takes at least **19** states. This exact tradeoff is why “perfect embedding” depends on what must be preserved. It is not a claim about the minimum for the ordinary six single-bit moves, for which the [earlier refinement](radix9_64_two_twenty_reports_aliquot_metagraph_20261209.md) is a different question.

## 3. Read the separator as a time slot: a genuine Collatz Cantor set

Take the shortcut Collatz map \(T(x)=x/2\) for even \(x\) and \((3x+1)/2\) for odd \(x\). Read the pair and its separator as three consecutive parity slots. By the [Bernstein–Lagarias parity conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf), a bit prefix fixes a unique dyadic residue. The three actual charts are:

| digit | parity word in time order | source mod 8 | \(T^3(x)\) |
|---:|---|---:|---|
| 0 | 000 | 0 | \(x/8\) |
| 1 | 010 | 2 | \((3x+2)/8\) |
| 2 | 100 | 5 | \((3x+1)/8\) |

A length-\(k\) ternary prefix occupies exactly one residue mod \(8^k\). Its inverse chart divides ultrametric distances by 8. The three branch images are disjoint residue cylinders, giving a \(2\)-adic Cantor set of dimension \(\log_8 3\), with \(T^3\) the full ternary shift there. Prefixing the central digit is the explicit self-similar embedding \(y\mapsto(8y-2)/3\), fixed at \(2/5\). The side exchange on all digits is a reversible symmetry of this symbolic set, not affine multiplication of the integer seed.

This channel does carry a height theorem: for positive source \(x\), each permitted branch obeys \(T^3(x)\le (3x+2)/8<x\). A positive integer cannot stay forever in the guarded set. More quantitatively, surviving \(k\) blocks while positive forces
\[
 x\ge\frac35(8/3)^k+\frac25,
\]
by iterating the affine upper envelope and using \(T^{3k}(x)\ge1\). This is an exact guarded subsystem, not a proof that arbitrary positive orbits enter it.

## 4. The literal clock match: 11, 41 and the 37-part of 999

Center the middle slot at its fixed point \(2/5\). On an odd modulus prime to 5, the centered variable is multiplied by \(\lambda=3/8\) per \(010\). These are actions of the specified finite parity word; at any finite depth the parity condition and the odd residue condition are compatible by CRT.

* Modulo 11, \(\lambda=-1\), hence 20 blocks give \(+1\). Modulo 41, \(\lambda=26\) has order 40, so 20 blocks give \(-1\). In original coordinates the latter return is the reflection \(x\mapsto4/5-x\). This is precisely the two-sheet sign of the old aliquot selector \(2^{10}\) on 11 and 41, now realized by the guarded middle digit. The \(-1\) on the 41 sheet is a multiplier, not a Legendre symbol (it is a square there).
* Modulo \(37\), \(\lambda=5\) has order 36, and \(\lambda^{36}\equiv1+15\cdot37\bmod37^2\). For the decimal block \(B=1000=1+27\cdot37\), \(B^{17}\equiv1+15\cdot37\bmod37^2\). Both \(B\) and \(\lambda^{36}\) generate the same principal units modulo \(37^e\) for every \(e\), by the unit first lift and binomial induction. Thus there is a **unique compatible speed** \(\eta_e\bmod37^{e-1}\) with \(1000^{\eta_e}\equiv\lambda^{36}\bmod37^e\). The first speeds from \(e=2\) are \(17,1275,45083,1564673\), successive 37-adic lifts. The 37-sided Collatz register, centered at \(2/5\), runs literally the same cyclic group of phase moves as the corresponding decimal remainder register.
* On the \(3^{3e}\) part of \(999^e\), \(1000\) is a unit but \(\lambda\) is not. After \(k\) centered Collatz blocks the kernel has \(3^{\min(k,3e)}\) points. The exact bidirectional repair is to keep the erased ternary strip or equivalently the missing fibre coordinate. At \(e=1\) the first three blocks drop a \(3\times3\times3\) stack of choices; the 37-clock still turns.

The original decimal exclusion kernel \((J-S)/999\) and the local three-digit “exclude the reflected digit” kernel \((J-S)/2\) have the same algebraic form after keeping their own alphabets: on centered symmetric/antisymmetric tests the multipliers are respectively \(-1/D,+1/D\). This is a structural parallel, not a claim that the decimal time series factors onto the guarded ternary kernel. The exact cross-scale identity is the shared 37-adic clock above. Separately, the base-9 clock modulo \(512\) has order 64, so it can coordinate the raw tilings; its time move need not preserve a guarded 27 subset. This keeps the real overlap, the one-sided loss, and the marked repair separate.
