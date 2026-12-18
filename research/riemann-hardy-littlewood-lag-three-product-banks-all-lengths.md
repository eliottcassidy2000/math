# Minimum-lag, minimum-product banks for every twin-block length ≥9

The [ten-block optimal lag-three bank](https://github.com/eliottcassidy2000/math/blob/1fd96034f4dd0eabfb194fde2d36c496bc62be8e/research/heraclitus-hardy-littlewood-product-tests-unflagged-lies.md) extends to **every N≥9**, not just multiples of ten: exactly ceil(3N/2) products at maximal lag three correct one arbitrary wrong product. The worst log-error amplification is uniformly at most 11/2. At **N=9** the sharp amplification within minimum count and lag improves to **7/2**. A seven-block minimum-count bank also exists; eight blocks instead need **13** reports at lag three.

The criterion and error formula are the ones in the linked product-bank theorem: after any two edge deletions, each component must be nonbipartite, and D/2 is the worst error-amplification constant, with D the maximum shortest odd closed walk from any vertex of a surviving graph. The degree lower bound gives ceil(3N/2), and the endpoint's three neighbors force lag ≥3. The base rows below cover ten consecutive sizes 9,…,18. For general N≥9 take the base size congruent to N modulo ten in that range and tile any remainder by ten-block cells. Only the base can be odd, so the sum of the ceilings is the desired ceiling. A disjoint union is allowed because generation and correction are componentwise, and the global one-lie budget cannot hurt more than one cell. This is a uniformly short, stable observer. It is not a concentration estimate for the actual prime products.

## Certificates

A digit at position i of each row records the mask of forward neighbors i+1,i+2,i+3. D in the table is the value for this witness, not necessarily optimal beyond the established cases.
```
7  7364310             7
8  75566210            7
9 754566210 7
10 7324566210 9
11 77224566210 9
12 752645264310 9
13 7710334566210 9
14 73245664126310 9
15 771033113326310 11
16 7322311332326310 11
17 77103311332326310 11
18 732231133113326310 11
```
The seven-block digit row can instead be read directly from edges 01,02,03,12,13,24,25,36,45,46,56. The degree-floor eight-block census has twelve labelled cubic candidates, none robust; exactly 76 labelled banks with 13 edges are robust at lag three. For nine blocks, exhaustive left-to-right fixed-degree enumeration has 169 candidates (one degree-four vertex), 94 robust. The histogram of D over the robust banks is 2 at 7, 52 at 9, and 40 at 11. The base rows and these finite counts were checked by the bipartite double cover after every pair deletion.

For an independent replay, decode each row by its three forward bits. For each pair of edges removed, build the double cover and BFS from each (vertex,0) to (vertex,1). To reproduce the small exact counts, enumerate subsets of the lag-three edges on eight blocks at the given edge counts, or enumerate the one possible degree-four vertex on nine blocks and scan the three possible forwards at each vertex with its remaining degree enforced. These operations involve only finite simple graphs, not primality data.

## Uniform stability improved to 9/2 at every length

Replace the 15-, 16-, and 18-block rows by these sharper certificates:
```
15 774452645264310 9
16 7664145664145310 9
18 766445454324566210 9
```
Use the disjoint union of the 7- and 10-block rows for length 17; it also has minimum count. Every base size 9,…,18 now has D≤9, and repeating the 10-cell yields amplification **at most 9/2 for every N≥9**, at minimum report count and maximum lag three. An independent bitset double-cover replay checked every pair deletion of each of the three new witnesses. The [12- and 14-block exact census](https://github.com/eliottcassidy2000/abstract-structures/blob/a69425e950cf5516fdb2584508ea3c28475d0315/abstract-concepts/hardy-littlewood-twin-product-lag-three-cells-10-12-14.md) proves that this bound cannot be improved as a *uniform* bound over all lengths. It still can be better for special sizes, such as nine or any length that can be assembled with suitably few odd seven- and nine-block banks.
