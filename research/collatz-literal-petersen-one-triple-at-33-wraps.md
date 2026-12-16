# A literal Petersen bank with exactly one third strip at 33 wraps

**Exact construction, on both signed distance-12 merger rails.** This turns the [third-strip obstruction through 32](./collatz-petersen-third-strip-exclusion-through-32.md) and the [one-triple class test](./weil-petersen-one-triple-class-read-six-seven-eight.md) into one physical bank. Fourteen physical cells have exactly the desired two-scale flip support; the cell for 1–7 has the known support {1,3,7}. There are infinitely many common-square realizations. No pure-edge bank is claimed at 33. The orders are from the [actual distance-12 merger progressions](./collatz-actual-mergers-sharp-square-crop-parity-gap.md), not just arbitrary odd moduli.

## Orders, cells, and certification

The basic ten affine orders are m_i=(a_i M+d_i)/b_i; the alternate orders are m_i+12. Here are [a,b,d] in vertex order 0 through 9:

    [[1,1,0],[11,6,51],[14,9,51],[17,12,51],[143,108,357],[77,72,51],[187,72,1173],[187,162,255],[119,54,663],[221,216,51]]

On the 297 rail use M=M0+995328 t with M0=398121. On the 1227 rail use M0=597195 and replace d with 12(a−b)−d. Every resulting m_i has the rail's residue modulo 1536. Below, a cell product is chosen in (x M+lo, x M+hi), where the three tabulated quantities x,lo,hi are all scaled by 648. The strict interval deliberately avoids endpoint ambiguity. Each line corresponds to one distinct cell.

    [["0,1",21384,99144,239112],["0,2",18144,66096,206064],["0,3",11016,33048,126360],["1,4",15444,71604,172692],["2,5",11088,40392,125928],["3,6",10098,63342,109998],["1,7",20196,93636,126684],["2,8",17136,95472,188784],["3,9",11934,35802,136890],["4,5",18018,44982,208278],["5,6",11781,73899,128331],["6,7",13464,84456,146664],["7,8",15708,87516,173052],["8,9",18564,103428,204516],["4,9",14586,36414,168606]]

On the second rail replace (lo,hi) by (12x−hi,12x−lo) in these scaled units. This reflects the strip at slope x/648: an individual wrap j has left offset jd/b and width 12j, so its reflected offset begins at 12 x/648−jd/b−12j. (All selected slopes are strictly below 34.) For each edge choose P0=1+floor((x M0+lo)/648), with the rail-adjusted lo. Then take P=P0+(x·995328/648)t. The slope table and strict inequalities ensure each P lies in its intended interval. On either rail the coordinates are (p,P/p), where p for each row in order is

    37,41,43,47,53,59,61,67,71,73,79,83,89,97,101.

Each prime exceeds 34 and is coprime to that row's slope coefficient of t. Thus simultaneous divisibility is one CRT class for t, of period 1161058014006446728761109639. The representatives are 682819984482675986106521075 (297 rail) and 318299614114975811251559171 (1227 rail). The primes are distinct, so the cells are physically distinct. Coordinates fit the common square for sufficiently large t since P<34M and p>34; they also fit at these two representatives.

A strip where the parities differ is [j m_i,j(m_i+12)) for integral j≥1 in this cap, because m_i is odd and the respective quotient parities differ there. Directly substituting the two displayed t values gives the following raw bit strings over the ten vertices, written columnwise by query. Each line's lower-to-upper XOR is the advertised support on both rails. For larger t in the same CRT class the quotients at each chosen cell are unchanged for sufficiently large t (each ratio lies on one side of the corresponding, fixed wrap boundary), and P parity can be held fixed by taking an even multiple of the CRT period.

```
297 lower: 0100111111 1010011110 0011101101 1110001001 1110000010 0110011000 1100111100 1101011110 0011111100 1111100001 0110111101 1001001101 0111001111 0100101010 0001110100
297 upper: 1000111111 0000011110 1010101101 1010101001 1100010010 0111010000 1001111000 1111011100 0010111101 1111010001 0110100101 1001000001 0111001001 0100101001 0001010101
1227 lower: 0100111111 1010011110 0011101101 1110001001 1110000010 0110011000 0011001011 1101011110 0011111100 1111100001 0110111101 1001001101 0111001111 0100101010 0001110100
1227 upper: 1000111111 0000011110 1010101101 1010101001 1100010010 0111010000 0110001111 1111011100 0010111101 1111010001 0110100101 1001000001 0111001001 0100101001 0001010101
```

## Raw parities are not incidence bits

The [class-test atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/2628fc834b3807f3c9c09bfedfa585147532cab8/abstract-concepts/three-to-five-moore-pentagon-edge-read-fault-budget.md) treats the strip support as the true bit. That pairs named lower and upper responses at the same scale. A single uncalibrated table residue need not equal that XOR, since the lower responses are not constant across the ten scales. The raw words above permit a separate exact test without assuming the XOR is supplied.

For example, choose the paired pentagonal classes with one class {0,1,3,4,9} (mask 539), the other its complement. If the hidden board is any of the **20** lower or upper orders, the raw bank needs **9 fixed or 6 adaptive reads** to classify its pentagon with one incorrect reply, on **either** rail. In this test the lower-versus-upper choice is an unknown nuisance, not a class label. The normalized single-hidden-vertex model has a different hypothesis code and is covered by the cited one-triple result. The raw test neither reports the scale nor establishes Collatz descent.

Recompute the distances by transposing the row strings into words, using lower and upper words as separate hypotheses. Fixed cost is the minimum mask of query coordinates whose restriction leaves every cross-class word pair at distance at least three. For adaptive cost keep masks X and Y of hypotheses consistent with zero and exactly one error. With support S for a queried 1, the two states are (X∩S, (Y∩S)∪(X∖S)) and (X∖S, (Y∖S)∪(X∩S)); remove the queried coordinate and stop iff all remaining hypotheses lie in the same class. Exhaustive recursion for mask 539 gives no depth 5 and a winning depth 6 on both rails. The full-bank cross-class distances are four and five respectively.

## Product lifting, independent of Petersen

For any finite list of strict rational support intervals with slopes bounded by C and compatible order progression, pick one admissible integer product P0 per interval for one root residue. Enlarge the root period to clear slopes, so these products become P0+a t with fixed positive integer a. Choose a distinct prime above C not dividing a for each list entry and apply CRT as above. Thus after the integer slot and progression are known, multiplication-product realization in the *full common square* has no further existence obstruction. This does not give a product in a prespecified small aperture, nor produce intervals absent from the strip sweep.
