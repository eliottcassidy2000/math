# A first eight-slot sign balance needs at least eight axes

In a fixed-magnitude sign cube take an antipodal transversal, allowing multiset selections of its labels. If its first nonempty integer balance has length eight, then its dimension d is at least eight. This is a direct certificate for the tight seven-axis case; it does not invoke the general small-variable threshold classification. It extends the [shortening-packet argument for six labels](https://github.com/eliottcassidy2000/math/blob/7b0b6ebc555f8e3bd496be4146d6d80d9f694fae/research/pollock-ten-sign-axes-first-six-slot-balance-threshold.md).

## Cover all named triples

In a first eight-term balance, take any three of the eight named occurrences. If their coordinate sums never equal ±3, their sum w is a sign vector. If the transversal chooses −w, it gives a four-term balance with the triple. If it chooses w, it gives a six-term balance with the other five. Hence every one of the 56 triples must lie on a monochromatic side of some coordinate's complementary 4+4 split. Each coordinate covers exactly eight triples, so at least seven axes are needed.

With exactly seven axes, every triple is covered exactly once. Fix named occurrence 0 and flip each coordinate so its bit there is 0. The seven blocks containing 0, after stripping 0, are triples on the other seven slots, and each pair appears exactly once. They form the Fano plane. This triple system is unique: choose the three lines through one point as its three disjoint pairs of other points. The remaining four triples each choose one point per pair, and covering each cross-pair exactly once forces one of the two parity classes, exchanged by flipping one pair.

Identify those seven points with the nonzero vectors in F₂³, the Fano lines with the nonzero vectors in each linear plane, and occurrence 0 with the zero vector. The full eight sign labels, encoded by ordinary bit masks, are therefore equivalent under permutations and sign flips to

    B = {0,85,102,51,120,45,30,75}.

Here coordinate j (numbered from zero) is the linear form with nonzero mask j+1 on the point's three bits. This applies even if one had allowed repeated labels in the initial proposed balance.

## Seven short implications: the tight Fano seed cannot extend

The global opposite of mask x is 127 xor x. An instruction “deny x via a,b,c” means that (x,a,b,c) has exactly two ones in every coordinate, so the transversal must instead take 127 xor x. Every line below can be checked by seven binary column sums, with all three cited labels already present.

| Initial branch | Deny | Via | Force |
|---|---:|---|---:|
| take 1 | 121 | 102,30,1 | 6 |
| take 1 | 103 | 120,30,1 | 24 |
| take 1 | 43 | 85,102,24 | 84 |
| take 126 | 43 | 0,85,126 | 84 |

In either branch mask 44 is denied by 51,75,84. Its opposite 83 is denied by 102,45,24 in the 1 branch and by 0,45,126 in the 126 branch. Neither branch can be extended. This leaves no seven-axis candidate.

## General shortening principle

If an antipodal menu has first balance of length 2k, every odd-sized proper subcollection of its named occurrences with size between 3 and 2k−3 must have a coordinate imbalance of magnitude at least 3. Otherwise replace that subcollection or its complement by the preferred sign vector, giving a shorter balance. For eight occurrences, the triple test produces complementary Fano blocks at its tight counting bound, but the four-slot restrictions forbid extending that tight design to the full menu. This is a finite sign-cube conclusion only. It is not a claim about unrestricted modular balances when sign counts reach the characteristic, nor about the integer Pollock representation height.
