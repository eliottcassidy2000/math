# Two marked arcs for the fourth binary digit

**PROVED.** For each odd \(41\le a\le55\), each \(m\in\{1,7\}\), and every \(K\ge6\), a tournament has
\[
H=m(a+34\cdot2^K).
\]
All sixteen constructions can use the same ten core labels, the same ordered list of \(K-5\) spacer vertices, and the same terminal \(z\). Always \(z\to0,z\to1,0\to1\). All other contacts of \(z\) and all arcs incident with the spacers are identical across the sixteen boards. Thus the terminal's two backwards arcs can survive every intervening core flip in moving between these representatives. Only the specified endpoints are guaranteed to have the stated response.

For the first pair alone a smaller shared width works. Take labels starting at zero and encode outgoing neighbors by bitmask. The seven-vertex core \((118,108,24,113,34,68,20)\) with marks \(\{1,6\}\) has \((b,R)=(41,272)\). The nine-vertex core \((478,428,56,368,482,449,390,268,4)\) with marks \(\{2,8\}\) has \((b,R)=(287,1904)\). Two dominating sources pad the first core to nine. Relabel each so that its marks become \(0\to1\). With the same \(j\ge1\) spacers the heights are exactly \(41+272\cdot2^j\) and seven times that number. [All sixteen raw cores and explicit padding](core_witnesses.py)

## Reading the two independent coefficients

For a tournament \(C\), append \(j\ge1\) vertices in transitive order and a terminal \(z\), starting from the ordinal sum. Reverse precisely the two comparisons from marks \(i,j'\in C\) to \(z\). The resulting height is \(b+2^j R\). To calculate \(R\), sum over the marks the counts of spanning words valid when the comparison entering that mark may fail. For the intercept, count all words in which the two marks occur consecutively and every comparison away from their mutual adjacency is valid. If their number is \(D\), then \(b=H(C)-D\). This follows directly by splitting a spanning order at the terminal into at most two ordered spacer runs. [Earlier two-run proof](../h25_children_f1_hecke_20261130/MODULE.md)

For a checker, write \(F(U,i)\) and \(L(U,i)\) for the number of paths on \(U\) starting and ending at \(i\), respectively. For a partition \(U\sqcup V=V(C)\) with \(i\in U,j'\in V\), the words counted in \(D\) contribute
\[
 L(U,i)F(V,j')+F(U,i)L(V,j').
\]
Summing over the partition gives \(D\). The separate relaxed response at \(i\) is \(\sum_{U\ni i} F(U,i)H(C-U)\), with the empty path counted once. These expressions use only integer subset recurrences.

Appending an unmarked core sink puts an additional vertex at the start of the spacer chain. Consequently it changes \((b,R)\) to \((b,2R)\). Prepending a core source gives a source for the entire tournament and preserves both coefficients. On the sixteen listed cores write \(R=34m\cdot2^s\). First append \(5-s\) sinks. For 287 use the alternate order-ten core in the replay with marks \(0,7\) and raw slope 7616. Each core then has at most ten vertices. Prepend sources until the orders agree and permute labels to send the two marks to \(0\to1\). The new common slopes are \(1088\) on the lower boards and \(7616\) on their sevenfold companions. This proves the assertion at all widths. Ten is the smallest common core order: by the complete census, at order nine the 287 core has only the normalized slope ratio 8 while the 385 core has only 16. Each needs at least nine vertices. The direct replay counts complete Hamilton paths before and after synchronization.

## What one old comparison can change

**FINITE-EXACT.** The smallest orders with two marks and slope of the required form are as follows. Here the slope exponent is free and the two labels may be anywhere.

| \(a\) | 41 | 43 | 45 | 47 | 49 | 51 | 53 | 55 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Core for \(a\) | 7 | 7 | 8 | 8 | 7 | 7 | 9 | 7 |
| Core for \(7a\) | 9 | 8 | 9 | 9 | 9 | 9 | 9 | 9 |

There is a sharp cost for switching between siblings on at most nine core vertices when the *slope and two marked comparison endpoints* must be retained. Fix \(m\) and the old order. The two cores must have the same raw response \(R=34m\cdot 2^s\) for some nonnegative \(s\). Permit every permutation that maps the unordered pair of marks onto itself under the chosen identification. Count precisely the internal arc orientations that differ. Intermediate heights and responses are unrestricted. The results are the minima over all such pairs and exponents.

| Sibling offsets | \(41,43\) | \(45,47\) | \(49,51\) | \(53,55\) |
|---|---:|---:|---:|---:|
| Lower minimum flips | 3 | 5 | 2 | 6 |
| Sevenfold minimum flips | 6 | 6 | 6 | 7 |

In particular, none of these sibling changes can be read by one flip in this universe. The lower \(49,51\) pair attains two. If the internal comparison of the two marks must also agree, the sevenfold minimum for \(49,51\) increases from six to seven. The result does not constrain larger cores, adding a vertex, changing the marked set, or using a different representation.

The census takes one ordinary nauty representative of each tournament on five through nine vertices (12, 56, 456, 6,880 and 191,536 classes respectively), tries every pair of marks, and checks each true sibling pair against every allowed identification. On at most four vertices \(b\le H(C)\le4!\), excluding the targets. The first table gives absolute minimum orders, since in every case a witness occurs by nine. A separate subset path checker measures the positive witnesses on the full tournaments with one, two and three spacers.

~~~sh
python3 -B core_witnesses.py
python3 -B core_census.py
~~~

The second command uses nauty's `gentourng` and a C++17 compiler. [Independent labelled checks](core_witnesses.py) · [Census and all relabellings](core_census.py) · [Subset scan](core_scan.cpp)


## Six successive choices with both marked comparisons fixed

**PROVED.** The [first 64 response certificates](two_mark_rows.txt) cover both multipliers for all odd offsets 25 through 87. The [next 64](sixth_rows.txt) cover 89 through 151. For each row, after appending unmarked sinks until its response is \(34m\cdot2^9\), the core has at most 14 vertices. Padding the rest with sources and relabelling the marked pair to \(0\to1\) gives **one order, one labelled pair, two slopes in sevenfold proportion**, throughout. Consequently
\[
 m(a+34\cdot2^K),\qquad a=25,27,\ldots,151,\quad m=1,7,\quad K\ge10
\]
all have actual tournaments. Starting from \(h_k=25+34\cdot2^k\) with \(k\ge10\), every node through **six** binary choices, together with its sevenfold, has the stated form: at depth \(i\) its offset is \(25+2d\), \(0\le d<2^i\), and its exponent is \(k+i\). To move to a child, append one spacer and flip differing unmarked core comparisons. The two backwards arcs, their mutual comparison and all other exterior incidences survive. Doubling a slope by appending core sinks and leaving it unchanged with new sources was proved above.

These finite tables cover a logarithmic number of heights up to any bound \(x\), allowing all widths. They establish no induction producing the next intercept and prescribed normalized response for an arbitrary address. The extended witnesses were discovered by partial searches at order ten; the assertions involving the sixth digit use the individually verified rows and do not require completeness at that order.
