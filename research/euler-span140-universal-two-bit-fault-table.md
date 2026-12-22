# Every Boolean output on the actual span-140 two-bit square
On [Kaczynski's four actual prime windows](https://github.com/eliottcassidy2000/math/blob/3f36dbaff2d9b2da0239b9a1c62e9da7706bd725/research/gilbreath-span-140-actual-same-wheel-xor-square.md) there is one injective joint read and nine copies of each private bit (physically distinct spans or residues). Other reads are constant. Consider any of the 16 Boolean labels on these four tapes, with h=2t+e+1<=10, up to permutation/complement of input bits and complement of output. The exact budgets are:

| Type | Fixed | Adaptive, e=0 | Adaptive, e>=1 |
|---|---:|---:|---:|
| constant | 0 | 0 | 0 |
| one coordinate | h | h | h |
| XOR or XNOR | 2h−1 | 3t+1 | 3t+e+2 |
| singleton or its complement (AND type) | 2h−1 | 3t+1 | 3t+e+2 |

The fixed classification follows from the relevant disagreement supports: a coordinate needs just its own star, while each of XOR and singleton has an opposite-output edge in each coordinate direction. Their two supports meet in the joint read. A pair differing in both coordinates is not more restrictive.

For a coordinate, restrict to a one-bit opposite-output edge for the standard h lower bound. The XOR adaptive theorem is Kaczynski's. It remains to show why a singleton, despite having fewer opposite-output pairs, costs just as much. Full two-bit recovery gives the same upper bound. The following private-only lower bound uses the singleton as the reference tape, relabeled 00. Give zero-valued private replies until one bit has been read t+1 times (if not reached, the reference and at least one neighbor remain possible). Let q<=t be the number of replies on the other bit. The still-possible reference and the neighbor on this other bit have respective remaining lie budgets t and t−q. Their truth values differ only on the other bit. The adversary can force 2t−q+1 more replies there by keeping both feasible until their combined mismatch budget is exhausted. Thus 3t+2 private reads are necessary on some branch. This does not require the fourth tape at all.

Without erasures, replace any joint read of an alleged faster protocol by two independent private reads and combine their reports; one or two corruptions in that pair cause at most one corrupt joint report. This reduces to the unlimited-private-copy lower bound, so at least 3t+1 reads are required originally. With e>=1 reserve one erasure for the joint read and spend e−1 on other probes. After e−1 erasures simulate the private lower-bound adversary. If the joint read is never used before the terminal private response that would first separate the candidates, spend the reserved erasure on that response. This gives the lower bound 3t+e+2. All upper bounds use the same physical copy budget already checked for XOR. Arbitrarily out-of-alphabet reports may be treated as known lies in those upper strategies.

There are 2 constant labels, 4 coordinate labels, 2 parity labels, and 8 singleton labels or complements. This gives both complete coverage and distribution across the 16 assignments. It says nothing about the other 28 tapes on the full 140-span template, or about Gilbreath's leading wall.
