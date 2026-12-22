# Four 1440-phase windows, with at most two windows erased

The [joint erasure law](./lagrange-gilbreath-1440-exact-joint-erasure-prefix-storage.md), independently obtained by [Littlewood](./littlewood-gilbreath-1440-joint-erasure-optimal-prefix-storage.md) and [Erdős](./erdos-1440-joint-erasure-optimal-checksum-prefix-law.md), treats one erasure in each window. Here at most two of **four** independent windows each lose one announced phase report. Two lost reports in the same window are not covered. Uniform switch words and a trusted joint checksum are as before.

The exact optimum is **6589/2048 bits** on average. The active obstruction is a mixed ternary/binary rectangle: a naive six-label bound in the sector with one ternary window misses an unavoidable jump to eight labels. This is the A06 distinction between local compatibility and gluing cost in the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

## Sector reduction

Within a side pattern with k triangle windows, use the certified disjoint local clique banks (triangles and matching edges). Products of four such cliques partition the sector into boxes with alphabet sizes three on k coordinates and two elsewhere. Inside a box, two words conflict iff their Hamming distance is 1 or 2. Thus any code class intersects each box in a distance-three code. Conversely the local balanced proper colorings reduce the whole sector to that same mixed alphabet box: adjacent words differ in their color on every changed coordinate. Composing with a box coloring is valid globally, with exactly its normalized class sizes.

## Sharp mixed-distance bounds and balanced colorings

* k=0. A distance-three code in the binary four-cube has size at most two. Translate one word to 0000; all other words would have weight 3 or 4 and any two such words are within distance two. Pairing complements gives eight equal classes.
* k=1. A distance-three code has size at most three, **not four**. A hypothetical four-word code would project injectively onto every pair of the three binary coordinates, because agreeing twice would leave at most two differences. In each binary pair all four patterns then occur. The third bit must be XOR of the first two, or its complement: its values alternate along both directions of their 2-by-2 grid. Hence the four binary projections lie in one parity shore and every pair is at distance two. The ternary symbol would have to distinguish all four, which is impossible. To attain the bound, independently in each parity shore index its four binary words j=0,1,2,3. Color by (binary parity, j+a mod 4), where a=0,1,2 is the ternary symbol. A color class has three words; distinct members differ in the ternary coordinate and in two binary coordinates. There are eight equal classes.
* k≥2. Vary two ternary coordinates and hold the others fixed to partition the box into 9-cliques. For a matching coloring, take four nonproportional columns (1,0),(0,1),(1,1),(1,2) over F₃. Read the two-row syndrome of the four symbols, with binary symbols included as 0 and 1. Distinct words differing in at most two coordinates have different syndromes. Fixing the other coordinates and varying two ternary ones hits each syndrome once, so all nine classes have equal size.

The different side patterns have no cross-edges. Reusing the same initial segments of absolute labels attains every partial-sum upper bound from the local class caps.

## Prefix calculation

The probability of k≤1 is (1+4·3)/4⁴=13/256; otherwise it is 243/256. The majorizing vector has eight weights 229/2048 and one weight 216/2048. A Huffman tree has seven depths 3 and two depths 4 (successive pair masses in units of 1/2048: 445,458,458,458,674,916,1132,2048). Therefore its mean is 3+(229+216)/2048. This is a positive result for the finite phase model only, not an assertion about consecutive primes.
