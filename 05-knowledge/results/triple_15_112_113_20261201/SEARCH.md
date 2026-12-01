# Cross-repository search for 15, 112 and 113

An authenticated GitHub inventory returned 25 repositories owned by `eliottcassidy2000`, four in the associated `eliott-monad` organization and four other collaborator repositories. A bounded local inventory added two distinct checkouts. This gives **35 repository identities**. Two had no commits and 33 had a searchable tip. [Personal math baseline](https://github.com/eliottcassidy2000/math/tree/ce1a6599dda77fb95e06a0f03311298d54882931) · [Organization math baseline](https://github.com/eliott-monad/math/tree/3b58be363e995530794eac1e3c9121274a64a66d) · [Collaborator math baseline](https://github.com/claude-monad/math/tree/6a063168a670fd64d7d3cb7f6690de52e0f25474)

The three named math repositories share one Git lineage. The organization tip is 3,888 commits behind the personal tip. The collaborator tip is a further 23,128 commits behind the organization tip, or 27,016 behind the personal tip. Repeated documents in these copies contribute once to the interpretation of a result. Other forks can also inherit upstream material.

The uniform snapshot search counts **files** containing each numeral. Several columns can include the same file. The last column counts files in which all three numbers appear in a short tuple or equation format, including all six permutations. [Snapshot verifier](snapshot_scan.py)

| Snapshot group | Repositories | Text files searched | 15 | 112 | 113 | Three-number format |
|---|---:|---:|---:|---:|---:|---:|
| Personal math baseline | 1 | 173,237 | 61,948 | 7,934 | 6,902 | 12 |
| Other personally owned repositories | 24 | 20,886 | 675 | 64 | 77 | 0 |
| Organization math archive | 1 | 164,436 | 58,331 | 7,413 | 6,350 | 10 |
| Organization repositories other than its math archive | 3 | 1,735 | 347 | 24 | 68 | 0 |
| Collaborator math archive | 1 | 12,120 | 5,482 | 465 | 273 | 0 |
| Other collaborator repositories | 3 | 25 | 4 | 0 | 2 | 0 |
| Other local checkouts | 2 | 75 | 7 | 0 | 0 | 0 |
| **Snapshot-path totals including shared copies** | **35** | **372,514** | **126,794** | **15,900** | **13,672** | **22** |

Across all 35 repository identities, 23 contain a literal 15, 11 contain 112, and 14 contain 113. Eleven have all three somewhere in the same snapshot. Two contain a short written triple, both in the shared math lineage. Of the 24 other personally owned repositories, 15 contain at least one of the numbers. Six contain all three somewhere. A private repository-by-repository receipt preserves all pins and individual counts outside this public tree.

The search enumerated all hosted repositories visible to the signed-in account through ownership, collaboration and organization membership. Each nonempty default branch was pinned to its commit OID. We streamed Git archives or read local Git blobs and scanned regular files of at most 32 MiB that decode as UTF-8 without NUL bytes. A numeral matches when neither neighbor is a decimal digit. The triple matcher tries permutations with one-line punctuation, spacing and common square-equation forms between consecutive numerals. This includes incidental tuples such as RGB values and permutation arrays. Other notations, intervening prose, line breaks and image-only documents can require a separate search. A separate scanner below the primary report follows history, including deleted files, under its own file-size and matching rules. [Git-history scanner](history_scan.py)

**Representative public matches.**

- At the \(q=7\) wheel, order 28 contributes two primitive prime divisors, 29 and 113, and the cumulative count first reaches seven at period 112. The wheel theorem specifies the permitted period family. The direct link to the other leg is \(2^7\equiv15\pmod{113}\), with \(15^2\equiv-1\pmod{113}\). [THM-5255, Zsigmondy wheels II](../../../01-canon/theorems/THM-5255-zsigmondy-wheels-ii-complete-criterion-least-periods-self-dual-and-brier-bounds-erdos-1950-and-the-readers-exact-moves.md) · [Wheel table](../wheels_spine14_shield_20261116/WHEELS2.md)
- In the alternating floor-unit tournament construction the four-step growth factor has minimal polynomial \(x^2-9x-8\); its discriminant is 113. This occurrence records a spectral growth rate. [THM-5212, bottleneck-free floor-unit languages](../../../01-canon/theorems/THM-5212-the-bottleneck-free-growth-bound-floor-units-compose-by-exact-hankel-laws-and-every-bottleneck-free-unit-word-grows-at-least-1.7699-per-vertex.md)
- The public mathlib fork contains a formal tactic test of \(\operatorname{lcm}(28,16)=112\). The connection to the wheel follows by adjoining the order-28 calculation above. [Pinned Lean example](https://github.com/eliottcassidy2000/mathlib4-planar-nullcone/blob/405d97b7be6fcdb290c27fd8232e0ce483333845/MathlibTest/Tactic/NormNum/Ext.lean#L194)
- An organization repository reports 113 as the extent of a computation of the two-graph/Euler-graph sequence. That is an index in an enumeration. In the same repository, THM-112 and THM-113 are identifiers. [Pinned enumeration table](https://github.com/eliott-monad/math-lean/blob/a85af3c84cb4ea0c911e6bf434951c6554509105/candidates/burnside_enum_extensions.md#L29)

The organization math tree contains 165,728 regular paths and 164,436 searched text paths. Four paths exceed 32 MiB. The full-file scan de-duplicates identical blobs during matching and restores each matching path when counting.

### What the adjacent-number matches contain

Nine of the ten organization math paths give the triple as a mathematical object. They fall into four research contexts already present in the shared lineage. The tenth is consecutive entries in a permutation array, in the order 15, 113, 112.

| Context | Paths | Role of the triple |
|---|---:|---|
| [September semicircle calculation](https://github.com/eliott-monad/math/blob/3b58be363e995530794eac1e3c9121274a64a66d/05-knowledge/results/collatz_mod6_20260917_pythagorean_semicircle.md#L35) | 2 | One of four primitive triples in the specified fibre with leg plus hypotenuse equal to 225 |
| [October Farey construction](https://github.com/eliott-monad/math/blob/3b58be363e995530794eac1e3c9121274a64a66d/05-knowledge/results/native_guard_moves_farey_20261023/farey/FAREY_MASSES_AND_NATIVE_CONDUCTANCE.md#L181) | 3 | At the complementary fractions 7/15 and 8/15, the Euclidean parameters are 8 and 7 |
| [Twin-prime and Pythagorean tree analysis](https://github.com/eliott-monad/math/blob/3b58be363e995530794eac1e3c9121274a64a66d/05-knowledge/results/twin_pythagorean_124_20261026/tree/RESULT.md#L211) | 2 | A witness that the odd leg 15 admits multiple primitive triples |
| [Residue-290 factor guard](https://github.com/eliott-monad/math/blob/3b58be363e995530794eac1e3c9121274a64a66d/05-knowledge/results/residue_290_transport_20261102/machines/RESULT.md#L61) | 2 | The factorization 1·15 and the nonunit factorization 3·5 give different triangles on the same odd leg |

The personal math baseline contains those same ten paths plus a centered-fibre Moore-graph calculation and its verification code. In the additional calculation the three numbers give the legs and hypotenuse of a primitive triangle. In total this makes **11 mathematical source paths in five contexts** at the personal baseline. The June collaborator math snapshot has no adjacent triple-format candidate. Its individual-numeral counts document an earlier stage of the same project. [Centered-fibre calculation](https://github.com/eliottcassidy2000/math/blob/ce1a6599dda77fb95e06a0f03311298d54882931/05-knowledge/results/moore_zero_set_centered_pythagorean_20261201/README.md)

### Additional local scope and replay

A bounded workspace inventory inspected the local Git project directories under the immediate home, Desktop, Documents and Documents/GitHub project levels. Most were copies of repositories already covered. Two additional distinct local checkouts were found and scanned from their committed tips. Across 92 regular files, 75 met the text filter. Seven files contained 15, and none contained 112, 113 or a triple-format hit. The local search excludes arbitrary nested dependency, application and cache directories.

The generic [snapshot verifier](snapshot_scan.py) accepts a Git repository and a pinned revision, or a tar archive on standard input. In a checkout carrying both math histories, run the following command from this note's directory to reproduce the organization math row and list its ten paths.

```sh
python3 snapshot_scan.py --git ../../.. --revision 3b58be363e995530794eac1e3c9121274a64a66d --paths
```

To reproduce the formal arithmetic example's repository counts directly from its pinned GitHub archive, run the following. A recheck on a local copy of the tournament project also reproduced its hosted snapshot counts.

```sh
gh api repos/eliottcassidy2000/mathlib4-planar-nullcone/tarball/405d97b7be6fcdb290c27fd8232e0ce483333845 | python3 snapshot_scan.py
```

The broader multiline [historical scan](HISTORY.md) identifies two additional mathematical contexts in the primary tree, bringing the total to seven before the frozen baseline. One numerical output encodes the 8/7 elliptic contact search, the other the square-sum reflection path and its tournament.
