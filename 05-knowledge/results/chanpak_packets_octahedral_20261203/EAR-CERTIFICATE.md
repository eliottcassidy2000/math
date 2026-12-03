# The last candidate donor at 421

**FINITE-EXACT.** The two balanced one-contact landing equations in the [pair analysis](PAIRS.md) and [donor inverse](donors.py) require a large strong donor with height $a$, response $b$, and marked ending count $e$ satisfying $(a,b,e)=(3e,p-2e,e)$ for the common prime/sevenfold target, where $p=211$ or $421$ and $25\le e\le p/5$ is odd. Thus $a\le249$. Screen *all* strong tournaments of orders 9 through 11 and all marks, retaining ordinary isomorphism classes. At every retained root, test every single arc. A usable flip must preserve both $a,b$ and change $e$.

| Sites | Strong classes with $H\le249$ | Retained one-vertex extensions before isomorphism | Candidate roots at 211 | Candidate roots at 421 |
|---:|---:|---:|---:|---:|
| 8 | 1,597 | Initial class archive | See direct lower-order test | See direct lower-order test |
| 9 | 1,094 | 6,340 | 1 | 0 |
| 10 | 380 | 2,168 | 0 | 1 |
| 11 | 19 | 119 | 0 | 0 |

For the nine-site root, the mask is 54,693,592,830, the mark is site 0, and $(a,b,e)=(111,137,37)$. Only the reversals on $47$ and $68$ preserve $(a,b)$, and each still gives $e=37$. For the ten-site root the mask is 32,947,767,607,293, the mark is site 1, and $(a,b,e)=(219,275,73)$. Only the reversal on $78$ preserves $(a,b)$ and it still gives $e=73$. These masks put bit 1 on a backward arc in lexicographic pair order starting at bit 0. In particular **all these neutral reversals have zero marked drop**, even allowing either orientation of the switch and a reducible other endpoint. The minimum strong height at order twelve is 375, and the strong floor is nondecreasing. [Busch's strong-tournament theorem](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) · [THM-1370, floor and hereditary argument](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)

## Why the enumeration covers every candidate

Every strong tournament of order at least four has a strong induced subtournament on one fewer site by Moon's theorem. Inserting a site into a Hamilton path shows that deleting a vertex cannot increase the height of a tournament. A child of height at most 249 therefore has a parent of height at most 249. Start with every such strong representative from the [eight-site archive](../a000568_intransitivity_families_20261026/data/classes_n8.tsv). Try all placements of one new site $x$ at each stage. A child is strong exactly when the new site both wins and loses against the strong parent. Canonical labelling by nauty's labelg collapses the retained children to one copy of each ordinary class. [Moon, *On Subtournaments of a Tournament*](https://doi.org/10.4153/CMB-1966-038-7)

For a parent on $V$ let $E_S(i),L_S(i)$ count the Hamilton paths of an induced subset $S$ ending and starting at $i$, respectively. Put $W_{ij}=\sum_{S\ni i,\ S\not\ni j}E_S(i)L_{V\setminus S}(j)$. If the new site loses to $I$ and beats $O=V\setminus I$, the child's height is exactly
$$\sum_{i\in I}E_V(i)+\sum_{j\in O}L_V(j)+\sum_{i\in I,\ j\in O}W_{ij}.$$
These terms put $x$ last, first, or between vertices $i,j$. After generating the children, a fresh endpoint recursion calculates $(a,b,e)$ at each mark and each surviving flip. Run **python3 -B ear_donors.py** in this directory with nauty's labelg and a C++17 compiler. [Enumeration](ear_donors.py) · [Extension height](low_ears.cpp) · [Independent rooted calculation](donor_profiles.cpp)

The [reducible-donor lemma](REDUCIBLE.md) extends this strong-donor test to arbitrary marked donors.

## Independent donor for a drop of four at 1,477

**FINITE-EXACT.** Allow a different strong donor from the known $215\to211$ switch, retaining the two factors $d=4$ and $s=1$. Among strong donors of orders ten and eleven with $a\le249$, nine marked ten-site roots and zero eleven-site roots have $e\ge4$ and satisfy $ah+br-e=1477$ for some receiver. The nine eligible roots admit fourteen arc choices preserving $a,b$. None decreases $e$ by four. Order twelve and above supply no strong donors in this height band.

This covers every receiver at this cutoff. At these donor orders $a\ge125$ and $ah\le1477$, so $h\le11$. A receiver with marked starting count one has the mark in its first strong component and a suffix of Hamiltonian count one. Removing the suffix preserves $h,r,s$. A strong component of height at most eleven has at most five vertices. Enumerating these gives thirteen distinct pairs $(h,r)$ at $s=1$. The independent-donor question for 1,477 at larger donor heights remains outside this check. Run **python3 -B ear_donors.py --independent-1477** to reproduce both the nine-root test and the complete common-donor census above.
