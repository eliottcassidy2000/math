# The universal six-sheet multipliers are exactly 12,18,24,…

This extends [the sharp least multiplier twelve](https://github.com/eliottcassidy2000/math/blob/4ee9d4bf53a53ee7f5dad3111963f3105fec2cd1/research/deck-orientation-six-sheet-sharp-universal-twelve.md). With the stock-lattice condition, a fixed multiplier works for all capacities and requests **iff it is a multiple of six and at least twelve**. In particular the universality of 18 does not follow by taking copies of the 12 construction.

## The rank test that handles determinant four

At a fractional vertex let J be the nonintegral coordinate positions; all coordinates outside J are integers, even if some happen to lie inside their intervals. The columns in J are independent. If |J|≤5, choose |J| independent rows including the row of ones, which can be extended to a row basis because it is nonzero. Reflect bits so one of the chosen columns has word zero. This is an integer row operation using the row of ones, and expanding the resulting small determinant gives a 0/1 matrix of order at most four. Its determinant magnitude is at most three (the four-cube minor census in the [five-sheet proof](https://github.com/eliottcassidy2000/math/blob/87846f0c1b00b5743e983c65747eb3b2382b7ba0/research/determinant-cover-five-sheet-doubling-saturation.md); smaller matrices embed by adding identity rows and columns). Cramer's rule applied after subtracting the already-integral columns shows that one integer among 1,2,3 clears all the fractional coordinates. In particular, a vertex with a genuine denominator four has *all six* basis coordinates nonintegral. None is stranded on a capacity wall.

Now take any multiple h of six with h≥12. Complete the independent non-bound columns to a full cube basis B. Determinants one through three clear directly. For determinant five, the existing inward move uses at most four units and changes each basic coordinate by at most 16/5; the nearest illegal integer is at least h/5+1≥17/5 away. That proof is unchanged.

For determinant four, there is nothing to do if the basic vertex clears at h. Otherwise the unscaled right-hand-side class in Z^6/BZ^6 has order four and the scaled class has order two. The quotient is cyclic and some outside positive-capacity column must have order four (the target class is in the stock subgroup). Move that column two units inward. Twice a generator clears the unique order-two class in either sign. Cramer's rule and the six-sheet minor bound give an absolute correction of at most 2·5/4 in any basic coordinate. By the rank test, before correction each scaled basic coordinate is at least h/4 inside both bounds; the first illegal integer is at least h/4+1>2·5/4 away. Thus no coordinate becomes illegal.

The earlier explicit unit stocks force divisibility by two and by three and exclude six. Together with the correction above this gives the full set of universal multipliers. The statement is about the abstract orientation model, not six sheets on the parameter cover.

## Without the stock-lattice check

The universal multipliers are instead exactly the multiples of 60. Sufficiency clears all possible basis determinants (1,2,3,4,5). For necessity keep only the six basis labels in each witness below, with stock one, and use the target B a/D. The feasible real vector is unique in each stock, lies in its box, and has exact denominator D.

| D | basis word addresses | a |
|---:|---|---|
| 3 | 0,1,6,10,18,28 | 1,0,1,1,1,2 |
| 4 | 0,3,5,9,17,30 | 1,1,1,1,1,3 |
| 5 | 0,3,5,14,22,25 | 2,2,2,4,4,1 |

The integral targets are respectively (2,0,1,1,1,1), (2,1,1,1,1,1), (3,1,2,2,1,1). These demands force divisibility by 3, 4 and 5. This separates an ambient lattice denominator, a stock-qualified multiplier, and the actual bounded feasibility of a particular request.
