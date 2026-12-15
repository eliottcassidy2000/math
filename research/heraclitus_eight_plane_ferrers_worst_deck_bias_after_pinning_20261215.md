# The worst orientation bias in a pinned Ferrers guard comes from pairs

Continue Euler's guarded relative-sheet six-clock in its elementary path model: choose zero or one of three colored moves per free orbit, with no adjacent nonzero moves in the given order. Pin any legal partial assignment, delete pinned sites and sites forced zero. The remaining graph is a union of paths. Condition on the observed relative sheet (the pair of complementary absolute sheet addresses). How badly can this bias the choice between its two members, as the number of free sites grows? We study only uniform marked placements, not a measure on geometric surfaces.

For N free sites, let I(t) be the independence polynomial of the free graph, and set A=I(3), B=I(1), C=I(-1), D=I(-3). Pinned moves translate sheet labels and do not change the maximum. For a weight-w binary character on the three marked endpoint bits, the sum over nonzero colors is 3-2w. Thus its signed count is I(3-2w). On dividing Walsh inversion by the relative class count, the largest deviation of one orientation's conditional probability from 1/2 is
```
max( |3B+D|/[2(A+3C)], |B-D|/[2(A-C)] ),
```
omitting a pair of zero mass. Indeed for weights k=0,1,2,3 the individual absolute counts are respectively (A+3B+3C+D), (A+B-C-D), (A-B-C+D), (A-3B+3C-D), each divided by eight. The ± bridges in the relative report cancel B and D but not in the orientation.

**Sharp asymptotic rate:** uniformly over legal pinnings, the maximum bias is O((5/7)^(N/2)). Disjoint two-site free runs attain (1/2+o(1))(5/7)^(N/2) for even N. They are realized by pinning the separating sites to zero, so this is a genuine worst family in the path model. For fixed twelve geometric marks the same formula is finite; the rate refers to the larger combinatorial guard family.

### Per-run bound

All four independence-polynomial evaluations multiply by runs. On a run of length n write A_n,B_n,C_n,D_n. Each follows X_n=X_(n-1)+t X_(n-2), starting at 1,1+t. Thus A_n≥(9/4)^n by induction, C_n is in {-1,0,1}, and B_n/A_n≤(3/4)^n. For the latter, n=0,1,2 is direct. The inductive inequality uses A_(n-1)/A_(n-2)≤3 for n≥3, which follows from reciprocating the ratio recurrence x -> 1+3/x, starting with ratios 4 and 7/4. The needed inequality is (4/3-1)·3 ≤ 3-(4/3)^2.

For D_n the characteristic roots have modulus sqrt(3) and difference of modulus sqrt(11), so |D_n| < 2·3^(n/2). Therefore |D_n|/A_n < 2·(4sqrt(3)/9)^n ≤ (5/7)^(n/2) at all n≥8: the squared ratio base is 336/405 and 2·(336/405)^4<1. For n=0,…,7 the (A_n,D_n) pairs are
```
(1,1), (4,-2), (7,-5), (19,1), (40,16), (97,13), (217,-35), (508,-74).
```
The same bound holds directly, attaining equality at n=2 among positive run lengths. After multiplication, C/A is at most (4/9)^N in magnitude, and B/A at most (3/4)^N. In the all-pairs example (A,B,C,D)=(7^t,3^t,(-1)^t,(-5)^t). Substitution proves the sharp rate, including the prefactor on that example. Direct enumeration of each individual run through eight sites verifies all four character sums.

The distinction is exact: relative fairness after pinning does not bound hidden absolute orientation at its own rate. The two-site blocks maximize the slow residual Fourier mode. This does not constrain placement frequency on the pinned determinant cover.
