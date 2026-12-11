# Joint ternary tetrahedra have six integral read types

[Nemenyi's composition theorem](nemenyi_joint_ternary_tetrahedra_exact_denominator_20261211.md) gives the largest denominator in a bank of independent ternary tetrahedra. The entire Smith list follows from one additional local test: the saturated singleton read lattice already lies inside the pair lattice. This lets a single ambient integer basis diagonalize all local depths, then a finite upgrade rule handles any joint degree budget. It is the ternary analogue of the [joint cubic Smith formula](lagrange_joint_cubic_seams_all_depth_smith_lattice_20261211.md), but the upgrades can save either one or two powers of three.

## The singleton defect is gone by depth two

On four ternary ports with sum zero, use integer digits x_i in {0,1,2}. The local state space has 27 points, labeled by three free inputs a,b,c and the forced fourth x_4. Let L_d be the integral indicator-row lattice at depth d. L_0 is the primitive count row, and L_3 is the whole lattice.

The singleton rows are the count and the two nonzero color indicators for each port. They have rank nine; their saturation adds only the division by three of the carry row

    g(x)=(x_1+x_2+x_3+x_4)/3.

To check this exactly, take the origin and six states with one free input nonzero, giving unit pivots for the count and first three pairs of indicators. The two remaining rows, the fourth-port indicators with those pivots removed, evaluated at the free triples (0,0,2) and (2,2,2) are (1,-1) and (0,-3), respectively. Thus a maximal minor is 3. A nontrivial mod-3 relation is sum x_i=0, so the saturation index is 3, not 1. The carry is integer-valued, and its original singleton coefficients, divided by three, are not integral in that independent nine-row generating set. Hence it generates the missing coset.

In the [ternary ring for the pair-read quotient](kaczynski_ternary_seam_integral_comparison_ring_20261211.md), the basis point (a,b,c) maps to (1+t_1)^a(1+t_2)^b(1+t_3)^c. Its constant is 1+3(ab+ac+bc-binomial(a,2)-binomial(b,2)-binomial(c,2)); its three linear coefficients are a,b,c. Weighting those four coefficients with g and summing over the 27 triples yields (333,42,42,42), which is zero after reduction modulo (9,3,3,3). Thus g belongs to L_2. This calculation uses the given marked comparison ring, not just its abstract additive invariants.

Consequently L_2 contains the full saturation of L_1. Choose a unimodular local basis respecting the count, the saturation of L_1, and then the Smith axes of L_2 in the remaining 18 coordinates. In the singleton block, the count splits off as a unit and the other eight coordinates have just one factor 3. In the remaining block, L_2 has three factors 3 and one factor 9 by the known pair quotient. The common basis therefore has these types:

| Number of axes | First degree | First coefficient | Upgrade |
|---:|---:|---:|---|
| 1 | 0 | 1 | none |
| 7 | 1 | 1 | none |
| 1 | 1 | 3 | degree 2 gives 1 |
| 14 | 2 | 1 | none |
| 3 | 2 | 3 | degree 3 gives 1 |
| 1 | 2 | 9 | degree 3 gives 1 |

## Tensor the basis, spend a total degree budget

Choose one local axis at each of r seams. Let b be the sum of its first degrees, A the number of chosen axes with first coefficient 3, and C the number with first coefficient 9. Joint degree D<b misses this axis entirely, giving one free summand. Otherwise the initial coefficient is 3^(A+2C). There are u=D-b extra reads; each upgrade costs one, and upgrades of the nine-type axes save two powers, so perform those first. With v=min(C,u), the joint Smith entry on this axis is

    3^( A+2C - 2v - min(A,u-v) ).

Indeed raw monomial reads factor by seam, and their row lattice is a sum of tensor products of the simultaneously diagonal local lattices. Thus any allocation gives a diagonal multiple, and the best allocation above is attainable in that lattice. The diagonal entries, once sorted, are the full Smith list. To count multiplicities, sum over all choices from the six rows of the table, using the listed multiplicities. This includes partial depths with free summands as well as the fully readable range.

For two tetrahedra at the first fully readable depth D=4, the entire list of multiplicities at (1,3,9,27,81) is (593,92,37,6,1). An independent exact replay started from the 1,697 raw indicator monomials in the 729 states and obtained this list by modular elimination through 3^5. For three tetrahedra at depth six, the multiplicities at 3^e, e=0,...,6, are (15863,2427,1032,282,69,9,1).

In particular D=2r has a unique largest factor 9^r, and one recovers Nemenyi's 9^(3r-D) exponent for 2r<=D<=3r. To see the upper bound directly, if not all upgrades can be used, the remaining exponent is at most twice the number of still-unupgraded axes. Any type with first degree one has already freed one unit of the total budget relative to degree two, and the count type frees two. Thus the number of unupgraded axes is at most 3r-D (including the case of no remaining obstruction). The all-nine axis attains the bound. The additional content here is the complete multiplicity list, including the lower-degree singleton carry.
