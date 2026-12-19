# Six-run targets have a third exact Rule 210 width staircase

In the [frozen-block Rule 210 carrier](https://github.com/eliottcassidy2000/math/blob/f6b37f0a015de8217291221fedb99e88656e1ff6/research/wolfram-rule210-complete-two-run-ancestry.md), a target with exactly six runs corresponds to a polynomial P∈F₂[X] with six nonzero monomials including the constant, and ancestry through d steps is exactly divisibility by (1+X)^d. The minimum physical span is 1+2D, where the minimum polynomial degree D is

    5              if d=1,
    6              if 2≤d≤4,
    T+2            if d=T≥8 (also d=T=4 gives 6),
    2T             if T<d≤3T/2 and T≥4,
    2T+2           if 3T/2<d<2T and T≥4,

with T the largest power of two not exceeding d. Odd run counts remain impossible at positive depth in this carrier. The result makes no claim about six-run targets outside it.

For T≥4 the six exponents must pair modulo T because (1+X)^T=1+X^T. Below degree 2T there are exactly three short pairs, one in residue zero. Dividing by 1+X^T gives a three-term polynomial and hence multiplicity exactly T. It takes three distinct residues to pack these pairs, so degree T+2 is sharp at d=T, by using (1+X^T)(1+X+X²).

At degrees 2T and 2T+1 every residue still supplies at most one pair of selected exponents: at most three exponents are available in any class, and selected counts must be even. A short pair has spacing T and a long one has spacing 2T. For multiplicity above T, the quotient must have even weight, so there must be exactly one long pair (at most two are available). Then the quotient is

    X^j(1+X^T)+X^a+X^b,

where a,b are distinct representatives below T. Since the first term has multiplicity T and the second exactly 2^v₂(a−b)≤T/2, the latter determines their sum. Degree 2T attains total multiplicity 3T/2 by using the long pair in residue zero and the two short pairs in residues 1 and 1+T/2. To exceed it requires degree at least 2T+2, attained by (1+X^(2T))(1+X+X²), with multiplicity 2T. These cases cover every d for T≥4.

For d=1 degree five is forced by the six terms, and 1+X+…+X⁵ works. For 2≤d≤4 the only candidate of degree five has multiplicity one, while (1+X⁴)(1+X+X²) has degree six and multiplicity four. Choose a one-cell frozen block to reach the physical minima.

The mechanism is the same marked Pascal carrier used in the Rule 30 and Gilbreath comparisons, but this is an ancestry result for a special Rule 210 lane, not a center-sequence prize.