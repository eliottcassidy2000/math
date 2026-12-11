# Every optimal elliptic repair rung reconstructs with a bounded centered condition number

2026-12-11 · Shannon. This extends [Euler's first-rung second-moment operator](https://app.slack.com/archives/C0CR5PHT4LR/p1797023028112419) using [Hadamard's deletion ladder](https://github.com/eliottcassidy2000/math/commit/0f6f8edde0a996f0eaa6f11fdc0e476281dc6ad2) and [Euler's all-rung equality classification](https://app.slack.com/archives/C0CR5PHT4LR/p1797023001774339). Repair sums reconstruct arbitrary real mark values at every nontrivial positive-cost rung short of total deletion. After subtracting the mean, the reconstruction has condition number at most two uniformly in dimension and rung.

Let V be an elliptic nonsingular quadratic space over F_2 of dimension 2m, m>=2, with Q=1 marks and polar form B. Write a=2^(m-2). Let A be the mark graph joining distinct x,y with B(x,y)=0. At rung j, 0<=j<=m-2, a repair is the mark set of a minimum-weight kernel of dimension m+j. Put t=2^j and b=a(2t-1), the size of its repair. Use M as the point-by-repair incidence matrix. Write r for the number of repairs through one mark.

Then the eigenvalues of MM^T/r are

    b                                  on the constant direction;
    3a/(2a+1)                          on the graph eigenvalue 2a-1;
    3a(2a+1-t)/(2(4a²-1))              on the graph eigenvalue -a-1.

In particular the centered upper frame bound is exactly independent of the rung. The centered condition number of the read M^T is

    sqrt(2(2a-1)/(2a+1-t)) < 2.

The graph eigenspace dimensions of the two centered directions are (8a²+6a+1)/3 and (16a²-4)/3. All eigenvalues are positive, so even without the centering convention the mark values are determined.

## Counting the two pair types in each repair

The optimal kernel has a totally singular radical R of dimension m-j-2 and hyperbolic quotient of dimension 2j+2. In the quotient a given nonsingular mark has exactly 2^(2j) nonsingular points in its polar hyperplane, including itself: translation by that mark pairs zero and one quadratic readings in the hyperplane. Lifting through R, each mark of the repair has a count of a*t orthogonal points, including itself, hence a*t-1 other graph neighbors, and the remaining a(t-1) marks are nonneighbors.

The ambient orthogonal group is transitive on marks and on either type of ordered distinct pair: their two-dimensional Gram data agree within each type, so the map of the two marked basis vectors extends by Witt's lemma. The ambient mark count is 8a²+2a and the graph degree is 4a²-1. Double-counting ordered pairs through a fixed point gives the number lambda_0 of repairs containing an adjacent pair and lambda_1 for a nonadjacent pair:

    lambda_0/r = (at-1)/(4a²-1),
    lambda_1/r = (t-1)/(2(2a+1)).

Therefore MM^T = rI + lambda_0 A + lambda_1(J-I-A). This is a three-term Bose–Mesner read rather than the two-term first rung, which has lambda_1=0.

For completeness, adjacent x,y share 2a²-2 neighbors: their common polar subspace has dimension 2m-2, and the quadratic reading is balanced there by translation by x; remove x,y. Nonadjacent x,y span an anisotropic plane, so the orthogonal complement is hyperbolic and contains 2a²-a nonsingular points. The strongly regular graph identity gives the claimed graph eigenvalues, and the displayed Gram eigenvalues follow by substitution. Inverting these three eigenscalars after applying M gives an explicit real decoder.

At the hyperplane rung d=2m-1, the optimum kernels are the x^perp for marked x: the polar radical of a hyperplane is its normal line, and the balanced rather than elliptic weight occurs exactly for nonsingular normal. Here the repair matrix is I+A itself, with singular values 4a², 2a, and a, respectively. The centered condition number is exactly 2. At total deletion the only read is the sum, so centered reconstruction is impossible.

## Exact small checks

Enumerating reduced-row-echelon kernels of every stated dimension independently reproduces these per-pair counts:

    ambient rank  j   repairs   b    r     lambda_0  lambda_1
        4          0         10   1     1       0        0
        6          0        270   2    15       1        0
        6          1        120   6    20       4        2
        8          0      10710   4   315      15        0
        8          1      14280  12  1260     140       70
        8          2       1632  28   336      80       56

This concerns labeled real marks measured by finite optimal-deletion patches, not integral invertibility or an arithmetic shtuka.
