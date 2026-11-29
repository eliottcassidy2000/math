# Exact single-arc height changes on Petersen wedge maximizers

**FINITE-EXACT.** A single Petersen edge can reverse while every other tournament arc stays fixed, both orientations attain the maximum 20 cyclic wedges, and the ordinary Hamiltonian path count increases by exactly two. Among all completions of one fixed labeled Petersen graph, 3,600 such unordered pairs occur. Their 11 lower counts are

\[
11865,\ 12479,\ 12547,\ 13111,\ 13121,\ 13199,\ 13373,\ 13509,\ 13619,\ 13627,\ 15069.
\]

**PROVED with finite-exact coefficients.** Take any of these pairs and any vertex outside the reversed edge. Replace that vertex in both tournaments by the same transitive tournament of size \(k\), with all external adjacencies inherited. For every integer \(k\ge2\), the resulting Hamiltonian path counts differ by an absolute amount other than two. This leaves multi-site substitutions and other receivers open.

The midpoint 11,866 is \(1\bmod3\), as required by the earlier perfect-number search. Reducing all eleven midpoints modulo 24 gives exactly \(\{0,6,8,10,12,18,20,22\}\). An even perfect number \(2^{p-1}(2^p-1)\) for odd \(p\ge5\) is zero modulo 8 and one modulo 3, hence 16 modulo 24. This excludes precisely these uninflated Petersen flips from matching even the midpoint residue at exponent 61. [Earlier local-to-global target question](../chanpak_apex_flip_local_global_20261122/README.md)

## A certificate explaining the change of two

Label the Petersen vertices \(0,\ldots,9\) by the two-subsets of \(\{0,1,2,3,4\}\) in lexicographic order. Disjoint sets are adjacent. Bit \(j\) in row \(i\) means \(i\to j\). The tournament with 11,865 directed Hamiltonian paths has outgoing rows

\[
(644,465,906,851,229,655,549,840,113,274).
\]

Reverse \(5\to1\). Row 1 becomes 497 and row 5 becomes 653. The two labels correspond to disjoint sets \(\{1,3\},\{0,2\}\), so this is an actual Petersen edge. The resulting tournament has 11,867 paths. In each graph orientation five vertices have outdegree one and five have outdegree two, and all 20 oriented two-step graph paths close cyclically.

Let \(c_j\) count unordered packs of \(j\) vertex-disjoint simple directed odd cycles of length at least three. On ten vertices the odd-cycle formula reads \(H=1+2c_1+4c_2+8c_3\). The following independent count enumerates the cycles by their least vertex and their disjoint supports. [Odd-cycle packing specialization](../moore_chanpak_counts_20261124/profile-transfer.md)

| Tournament | \(c_1\) | \(c_2\) | \(c_3\) | \(H\) |
| --- | ---: | ---: | ---: | ---: |
| Before | 2,646 | 1,455 | 94 | 11,865 |
| After | 2,639 | 1,459 | 94 | 11,867 |

The change comes from seven fewer single cycles and four more disjoint pairs. Their contributions are \(-14+16=2\).

## Enumeration and the full spectrum

There are 15 marked graph edges. Of their \(2^{15}\) orientations, 1,968 are balanced, meaning all outdegrees are one or two. The permutations of the five ground labels act through \(S_5\), and global reversal preserves \(H\) by reversing each path. Under the combined action there are ten orbits of balanced graph orientations, one of size 48, two of size 120, and seven of size 240. Each orientation prescribes 20 complementary arcs at the middle vertices of its directed wedges, all distinct by girth five. Its ten remaining complementary arcs therefore give \(2^{10}\) completions.

| Quantity on the fixed labeled support | Value |
| --- | ---: |
| Tournaments attaining the cyclic wedge maximum | 2,015,232 |
| Distinct ordinary path counts | 1,890 |
| Minimum \(H\), with multiplicity | 8,175 in 48 tournaments |
| Maximum \(H\), with multiplicity | 15,549 in 960 tournaments |
| Unordered sharp pairs differing on one Petersen edge | 1,720,320 |
| Such pairs with equal path count | 36,000 |
| Such pairs with absolute change two | 3,600 |

For each orbit representative, the program loops over every assignment of the free bits and computes the number of paths ending at \(v\) on a subset \(S\) by summing over the allowable penultimate vertices in \(S\setminus\{v\}\). For each of the 15 single-edge reversals it tests whether the existing complementary arcs satisfy all the new wedge constraints. The orbit size weights each representative. Increasing pairs are counted once, and moves with equal counts are divided by two.

## The obstruction at all clone widths

Fix an original tournament \(T\) and a site \(v\). In any Hamiltonian path of its inflation, deleting the entire \(k\)-vertex transitive block gives a permutation of the nine outside vertices. Choose the \(j\) gaps of that word occupied by a nonempty run of block vertices, including possible endpoint gaps. The word is admissible when every empty interior gap is a forward arc and every occupied gap admits its indicated external incidences with \(v\). Write \(B_j(T,v)\) for the number of admissible word and gap-set choices. Each surjection from the \(k\) labeled block vertices to the \(j\) ordered runs yields exactly one path, because each run must be increasing. For \(k\ge1\),

\[
H(T[v\leftarrow\mathrm{Tr}_k])=\sum_{j\ge1} B_j(T,v)\,j!{k\brace j}.
\]

Consecutive gaps cannot both be occupied, since the intervening outside vertex would require both arc directions to \(v\). Hence \(j\le5\). For the 28,800 choices of an increasing pair and an untouched site, there are 87 distinct difference vectors \(\delta_j=B_j(T',v)-B_j(T,v)\). Inclusion-exclusion expresses the difference minus either target \(s\in\{-2,2\}\) as

\[
F_s(k)=\sum_{i=1}^m a_i i^k,\qquad
a_i=\sum_{j=i}^5(-1)^{j-i}\binom ji\delta_j-s\mathbf 1_{i=1}.
\]

Here \(m\) is the largest index with \(a_m\ne0\). For all 174 integer vectors the code tests \(F_s(k)\ne0\) for \(2\le k\le20\) and verifies the strict inequality

\[
|a_m|m^{20}>(m-1)^{20}\sum_{i<m}|a_i|.
\]

Since \(m/(m-1)>1\), the leading term dominates at every greater integer width as well.

## Reproduction

Run in this directory. The spectrum output appends one row per attained height giving its labeled multiplicity and an indicator for a sharp arc move from that height to the height two above. The profile output appends the 87 difference vectors with multiplicities.

~~~sh
c++ -std=c++17 -O3 petersen_sharp.cpp -o /tmp/petersen_sharp
/tmp/petersen_sharp --spectrum
/tmp/petersen_sharp --profiles
~~~
