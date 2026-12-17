# Direct four-query Mondrian seam and the dyadic family

[The 24-piece contact atlas](https://github.com/eliottcassidy2000/math/blob/27240133a6600790e8d06e10fd77875122d0194b/research/mondrian-24-ferrers-contact-atlas-and-binary-read-budgets.md) reduces the moving seam to a strict shuffle of four A's and two B's. Number the positions of the B's a<b. Write E(k,j) for the query “exactly j B's in the first k positions”. This is a physical contact: path cell (k−j,j), with the atlas's ordering of rows and columns (index from zero).

## Six positions: a direct four-query decoder

Start with E(2,1).

* If yes, a∈{1,2}, b∈{3,4,5,6}. E(1,1) gives a. E(4,1) splits b into {3,4} versus {5,6}; E(3,1) or E(5,1) finishes.
* If no, ask E(4,1). If yes, a∈{3,4}, b∈{5,6}; E(3,1) and E(5,1) finish.
* If both answers are no, the only pairs are (1,2),(3,4),(5,6). E(2,2) isolates (1,2), then E(4,2) distinguishes the rest.

All 15 pairs are distinguished, and ceil(log2 15)=4. The 8|7 split comes from exact-one, not from ordinary breakpoint comparison. In fact comparing any single A_i with any B_j cannot give four reads. The first comparison asks whether a≤k or b≤k (possibly negated), and for k=1..5 the sizes of its yes sets are respectively 5,9,12,14,15 and 0,1,3,6,10. None splits 15 into two groups each of size at most 8. Five comparisons suffice by merging the sorted lists, so the comparison-only optimum is exactly five.

## Arbitrarily wide seams, still two upper breakpoints

For n=2^t slots with t≥2, the sharp clean adaptive count is 2t−1. The lower bound is ceil(log2 binom(n,2)). Query E(n/2,1). If one B lies on each side, conditions E(k,1) binary-search a and b independently on their halves, using 2(t−1) extra queries. Otherwise E(n/2,2) chooses the half containing both, and recursion within that half uses at most 2(t−1)−1 extra queries (zero when only two slots remain). The number of B's before a recursive interval is known, so recursive tests remain individual physical contact questions.

For *every* n≥3, the fixed clean optimum is n−1 and the fixed one-flagged-erasure optimum is 3n−5. The n−1 middle tests reveal the interval a≤k<b exactly. At each internal rank, an adjacent A/B swap can change just the two contacts on that rank; thus at least one read per rank is needed. For erasure resilience both changed contacts must be read. At rank 1 the swap toggles the two possible cells, and likewise at n−1. At each of the n−3 inner ranks one swap realizes the 0↔1 contact change and another realizes 1↔2. Thus every nonconstant contact must be read: 4+3(n−3). This bank suffices since different paths choose different cells on at least one rank and differ in two reports there. It also explains why no number of such binary contact reads can correct one arbitrary wrong report.

These are strict shuffle contact charts, not geometric realizability claims about new equal-area integer Mondrian tilings. The distinction between a cell being visited and a single breakpoint being earlier is the same structural distinction as between a marked state and a retained path statistic.
