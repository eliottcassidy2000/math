# What multiplication by 2p and 7p recovers from the PPVW rows

**CITED.** The two tables in PPVW §8.3 have different populations. For the 15 prescribed rational torsion groups on printed page 23, the height exponent \(a_T\) comes from counting elliptic curves of exact torsion type. The column \(1+\lfloor24a_T\rfloor\) is a **heuristic threshold** for finiteness *above* that rank. It is meaningful to recover the historical row from a torsion group even when its proposed threshold fails. Jaswal reports infinite families of rank at least six for \(C_2\times C_4\) and at least four for \(C_2\times C_6\), versus predictions five and three. [PPVW §§8.2–8.3](https://jvoight.github.io/articles/bounded-ranks.pdf#page=23) · [Harron–Snowden](https://arxiv.org/abs/1311.4920) · [Jaswal, rank six](https://manvirjaswal.github.io/papers/z2z4-rank-6/) · [Jaswal, rank four](https://manvirjaswal.github.io/papers/z2z6-rank-4/)

| Historical threshold | Exact rational torsion types | Number |
|---:|---|---:|
| 5 | \(C_5,C_6,C_2\times C_4\) | 3 |
| 7 | \(C_4\) | 1 |
| 9 | \(C_3,C_2\times C_2\) | 2 |
| 13 | \(C_2\) | 1 |
| 21 | trivial | 1 |

The other seven rows occur at three (\(C_7,C_8,C_2\times C_6\)) and two (\(C_9,C_{10},C_{12},C_2\times C_8\)). In particular, the cyclic groups of **orders 7, 8, 9** lie on thresholds **3, 3, 2**. The five high threshold labels also equal the five Platonic vertex counts plus one. In this dictionary the common number is exactly \(24a_T\) before adding one on the eight selected rows. [Previous solid and height comparison](../platonic_fermat_torsion_budgets_20261201/README.md)

## Two image sizes recover the exact torsion type for every prime at least 11

**PROVED.** Let \(T=E(\mathbf Q)_{\rm tors}\). For any prime \(p\), measure
\[
 U=|[2p]T|,\qquad V=|[7p]T|.
\]
These two integers determine the isomorphism type of \([p]T\). For every \(p\ge11\) they determine the *original* \(T\) among all 15 rows. Indeed, set \(S=[p]T\), \(n=|S|\). Then \(U=n/|S[2]|\) and \(V=n/|S[7]|\); the denominators are coprime, so
\[
 n=\operatorname{lcm}(U,V),\qquad |S[2]|=n/U.
\]
Every subgroup of a Mazur group has one of the same allowed types. The order already distinguishes all but the orders 4, 8 and 12. At those orders the alternatives are the cyclic group and \(C_2\times C_{n/2}\), whose kernels under doubling have sizes two and four. This proves injectivity. At \(p\ge11\), multiplication by \(p\) is invertible on every allowed group. These are measurements of group images and give no information on the free rank of a particular curve.

| Prime in both multipliers | 2 | 3 | 5 | 7 | at least 11 |
|---|---:|---:|---:|---:|---:|
| Distinct pairs \((U,V)\) on the 15 rows | 8 | 11 | 13 | 14 | 15 |

At the prime seven only the trivial and \(C_7\) rows become indistinguishable. At \(p=2\) the eight different image groups are the cyclic groups of orders \(1,2,3,4,5,6,7,9\). The eight groups on the chosen five thresholds land in only **four** of these images, of orders \(1,2,3,5\). Thus the number eight counts two different sets here. More precisely the eight selected rows land with multiplicities \(3,2,2,1\) in those four images. At \(p\ge11\), the two threshold-nine rows give \((3,3)\) and \((1,4)\); the threshold-seven row gives \((2,4)\), and \(C_7\) gives \((7,1)\).

One can coarsen the **proved height exponents** by this operation. For a fixed pair of observations, its population is a disjoint finite union of exact torsion families, so its exponent is the maximum of their exponents. For the eight possible doubled groups just listed, the resulting historical thresholds in that order are \(21,7,9,3,5,2,3,2\). For example the doubled group \(C_3\) merges original groups \(C_3,C_6,C_2\times C_6\) with respective thresholds \(9,5,3\). This hiding of a family by a larger counting exponent is independent of the eventual ranks in any of those families.

The same 15 rows can also be recovered from four supersingular local embedding tests and one intrinsic bit. The two image sizes above act directly on the given rational torsion group. [Ogg-prime probe construction and metagraph Pfaffians](../ramanujan_ogg_torsion_flags_20261203/README.md)

## The two nines have a sharp common extension

The unique Mazur group containing *both* a subgroup of type \(C_3\) and one of type \(C_2\times C_2\) is \(C_2\times C_6\). Their orders are coprime, so they generate a subgroup of order 12 containing the entire Klein four-group; the classification leaves only that possibility. It belongs to the historical threshold-three row. Its newer rank-four family illustrates why a statement about possible subgroup incidences and a statement about limsup rank have different force.

At the two five-site tournament nodes with nine Hamilton paths, the actual vertex automorphism groups are **both trivial**, as checked on all 120 permutations of each set of masks. Thus neither abstract threshold-nine group acts there by vertex symmetries. The nodes share every unmarked ordered path-cover coefficient. After marking one vertex, their common physical arc can give any prescribed even gap \(2p\). This is a constructive use of the two nine-tiling nodes independent of the elliptic row analogy. [Exact twin masks and switch recurrence](../torsion_24_prime_graphs_20261129/NINES.md) · [Seven-sheet tournament construction](TOURNAMENTS.md)

For the prime probe (not the torsion group) the three observations \(\#\operatorname{Fix}(g^7),\#\operatorname{Fix}(g^8),\#\operatorname{Fix}(g^9)\) distinguish all five cycle types of the septic action. The five selected historical threshold lengths conflate multipliers of orders two and six. Thus 8 has a specific experimental role even though it is absent from that threshold list. [Full return table](SEPTIC.md)

Run `python3 torsion_check.py` to reproduce the exact image partitions, the common extension and the twin stabilizers.
