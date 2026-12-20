# Five mixed interval guards for the eight-prime row-174 panel

Keep the [optimal final-prefix panel](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md) Q={3,5,7,11,13,61,809,5897}. In the submodel of superpositions of the [twelve known adjacent bad edits](https://github.com/eliottcassidy2000/math/blob/d1658baa57e2caf4e1f15d1dc139361e244b0c45/research/shannon-gilbreath-eight-million-adjacent-balanced-witness-census-eight-lower.md), five additional fixed interval checks are necessary and sufficient against erasure of any one prime test or interval report. The five-check bank of minimum total rank span **432,990** also achieves the minimum longest span **432,976**.

Each adjacent balanced edit shifts only cut i+1 (for zero-based first gap index i), by +2 or −2 in the half-gap sum. Its rejection list intersected with Q is shown below:
```
1319936  2  3,13
1319937  -2  5
1319938  2  3
1319943  2  11
1319945  2  61
5417988  -2  5897
5417991  -2  5
5417992  2  3
5850968  -2  13
6957867  -2  809
6957875  2  7
6957876  -2  3,11
```
At the following cut pairs, query the interval sum modulo 3 and compare to its reference residue:
```
1319937 1319938
1319943 1319945
5417988 5417991
5417992 5850968
6957867 6957875
```
If an interval report is erased, Q is intact and rules out any moved cut. If prime p is erased, only cuts whose sole Q rejector is p can move. Each interval pairs two cuts with different sole rejectors; at most one endpoint can move. Its nonzero shift is visible mod 3. This argument covers all compatible superpositions, not just single edits.

For necessity, erase a singleton edit's sole rejecting prime. The bad tape remains invisible unless an interval ends at its cut. Ten such cuts need five intervals, and five intervals must form a perfect matching on those cuts. The only forbidden pairs are (1319937,5417991) and (1319938,5417992): both ends have the same sole prime and the same signed shift. Switching both and erasing that prime hides the interval disagreement. The two swaps in each forbidden pair are millions of gaps apart, hence have disjoint depth-174 cones, so the superposition remains a legal bad tape. The count of admissible pairings is 945−105−105+15=750.

Every odd gap between successive marked cuts must be crossed by at least one edge. The displayed adjacent pairing saturates all odd gaps and crosses none of the even gaps. Since every gap has positive length, this gives the unique minimum total span. The split after the seventh mark at 5417992 leaves seven marks below and three above, forcing a span of at least 5850968−5417992 = 432976, attained by the same bank.

The twelve edits are a submodel, not a proof that these guards protect row 174 against erasure on the entire 8,388,608-half-gap tape. Arbitrary correlated edits need not be superpositions of these swaps.
