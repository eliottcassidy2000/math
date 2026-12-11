# Eight left-permutive gates split into distinct inverse-clock types

In a radius-one binary gate f(l,c,r)=l XOR g(c,r), the sixteen truth tables for g pair by output complement, giving eight cases. On a mixed periodic target of least spatial period m, record the possible factors d for which a periodic predecessor has least period dm. These are the cycle lengths of the two-seam return map (c,r)↦(a XOR g(c,r),c) as a runs through one period of the target right to left. A factor 3 or 4 is not possible merely because the seam has four states; the two affine gates below realize them in different ways. The four nonlinear classes, including the OR gate of raw Rule 30, all have **exclusive 1-or-2 behavior** on any given mixed target.

Use the truth-mask order (00,01,10,11) from least to most significant, masks 0 through 7; complement takes mask g to 15−g and interchanges the target letters.

| Mask | Neighbor function | Possible inverse factors on mixed rows |
|---|---|---|
| 0 | constant | 1 only |
| 1, 2, 4, 7 | nonlinear corner gates (7 is NAND, complementary to OR) | 1 or 2, never both for one target |
| 3 | 1 XOR c | 1 or 2, never both for one target |
| 5 | 1 XOR r | for even m: 1 or 2 exclusively; for odd m: 1 and 2 together, or 4 alone |
| 6 | c XOR r | if 3 does not divide m: 1 and 3 together; otherwise 1 or 2 exclusively |

## Nonlinear gates: real compression, not just finite state

For masks 1,2,7, the two-letter maps for 01 and 10 both have rank two, by applying the displayed two-state-bit recurrence to four inputs. A mixed cyclic word contains such an adjacent pair, and cutting there puts the entire composition at rank at most two. For mask 4, 00 and 11 instead have rank two. The only mixed primitive cyclic word avoiding both is a rotation of 01. Its return map on seam indices 0,1,2,3, when read in that order of target letters, is (2,2,3,2): a unique two-cycle. Complementing exchanges the letter names and does not affect the conclusion. A rank-two deterministic return has either fixed points or a two-cycle, but not both. Both factors occur in each corner class; for masks 1 and 7 the words 01 and 001 give factors 1 and 2, respectively; for masks 2 and 4 they give 2 and 1. The words are stated in sweep order.

## Affine gates: genuine permutations and extra factors

The constant neighbor function gives the unique shifted predecessor. For 1 XOR c the predecessor sweep is a one-bit translation; its parity gives either two fixed points or one two-cycle. For the right-coordinate projection plus a constant, the seam's linear part swaps the two coordinates each step. When m is even the return is a translation, hence identity or order two. When m is odd, its square translates both coordinates by the sum of the affine offset bits, which is the XOR of all modified output letters over the period. If this sum is one the return is a four-cycle. Otherwise an affine swap has two fixed points and one two-cycle. For XOR the one-letter linear part has order three and no nonzero fixed vector. When 3 does not divide m the affine return has a unique fixed point and is conjugate to its linear part by a translation. The other three points form one cycle. When 3 divides m the return is a translation and again gives only 1 or only 2.

Thus sharing the same four-state seam and the same number of local binary tilings does not imply the same spatial clock. In the OR class, exclusivity is a compression theorem for mixed rows. In the two special affine classes, higher factors arise from actual permutation monodromy. These are circular boundary laws, not claims about the infinite single-seed center column.
