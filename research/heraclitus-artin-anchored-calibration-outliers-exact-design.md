# Outlier-robust anchored calibration: exact read counts and grid ratios

This extends [Weil's anchored Chebyshev design](https://github.com/eliottcassidy2000/math/blob/12363e3bfacf9041646df93f00b93a489fb81089/research/artin-multigrid-calibration-anchored-chebyshev-design.md) in a different direction from [Euler's resolution-dependent bounded noise](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8f554fd8ff5aadbb1c1a3de8933bdc2757806fe0/research/artin-two-grid-resolution-dependent-noise.md). The true scalar signal on [0,1] is a degree-at-most-k polynomial p with p(0)=0. Read N labeled values, each within η>0 of p except for at most s unrestricted outliers. The target is the leading coefficient at degree k. A repeated physical read, where allowed, is a separate slot with its own error and counts toward the same outlier budget.

## Exact minimax formula and the cost of retaining the fault-free constant

For a set of labeled slots I, let L(I) be the maximal absolute leading coefficient of a degree-at-most-k polynomial anchored at zero and bounded by one on I. Set L(I)=∞ if I does not have k distinct positive nodes. For a fixed design the exact deterministic worst-case error is

    η max_{|I|=N−2s} L(I),

with infinite error if N−2s<k. For the upper bound, two feasible polynomials agree to within 2η on the intersection of their good slots, which contains an I of the stated size. Output the midpoint of the feasible range for the leading coefficient. For the lower bound, choose a polynomial attaining the maximum at some I and use the two opposite polynomials scaled by η as true signals. Report zero on I. Split the remaining at most 2s slots into two blocks of at most s and report one true polynomial's value on each block. Both worlds satisfy all constraints. The same argument with unbounded leading terms covers the infinite case.

Let L*=2^(k−1)(1+cos(π/(2k)))^k be the fault-free Chebyshev constant. A finite subset I attains exactly L* iff all k positive alternation nodes occur in I. Sufficiency is the original interpolation argument. For necessity, start from its extremal monic polynomial, which has absolute value 1/L* only at those k nodes in [0,1]. If a node is missing, solve for a degree-at-most-(k−1) perturbation vanishing at 0 with opposite sign at all retained extremal nodes. There are at most k−1 such nodes, so interpolation suffices. A sufficiently small perturbation strictly reduces the finite supremum because all the other sampled values have slack. For k=1 and no retained extremal nodes, the unperturbed polynomial already has strict slack.

Consequently the exact fault-free constant with s outliers requires 2s+1 copies of each of the k alternation nodes, and those copies suffice. The sharp fixed budget for preserving that constant is k(2s+1) when repeats are available. Below that budget even allowing clusters of arbitrarily close nodes cannot equal the constant in the limit for a fixed N: the optimum over [0,1]^N is attained. To see this, the monic infimum defining 1/L(I) is an infimum of continuous functions of the slots, hence upper semicontinuous. Thus the maximum L in the risk formula is lower semicontinuous on a compact set. If only distinct nodes are allowed, the repeated design can be approximated by clusters, giving the same infimum with k(2s+1) slots.

## Quadratic target at the minimal redundancy

For k=2 and N=2+2s, the least possible worst-case error is exactly

    η (sqrt(N)+sqrt(N−1))².

The unique sorted grid attaining it has nodes

    x_j = (sqrt(j)+sqrt(j−1))/(sqrt(N)+sqrt(N−1)),  j=1,...,N.

Proof: after deletion only two nodes remain. On 0<x<y the pair norm is (1/x+1/y)/(y−x), from the coefficient of [p(y)/y−p(x)/x]/(y−x). At fixed x the norm decreases as y increases, so only adjacent pairs can be largest. To test whether the maximum is at most L, scale all nodes by sqrt(L), making the required pair norm at most one. The second scaled node must be at least sqrt(2)+1, since for a fixed second node y the best first node is (sqrt(2)−1)y. For every later pair with first node x, its second node must be at least g(x), where g is the positive root of

    y−x=1/x+1/y.

The function g is increasing for x>=sqrt(2)+1. Indeed y−1/y=x+1/x, and the latter is strictly increasing on x>1. Thus the minimal possible sequence starts with 1,sqrt(2)+1 and follows this equality. Direct substitution gives its jth node sqrt(j)+sqrt(j−1), telescoping the reciprocal terms. The last scaled node must fit in [0,sqrt(L)], giving exactly the displayed L. All inequalities must be equalities to attain it, including the first-pair optimizer, which proves uniqueness. At one outlier, four distinct resolutions suffice and the exact penalty is 7+4 sqrt(3), instead of the clean 3+2 sqrt(2). Five fixed slots cannot retain the clean constant; six slots with three reads at each clean alternation point can.

This is a deterministic reduced scalar calibration model. The outlier count is attached to read slots, not arbitrary corruptions of the underlying mesh or theorem. Nothing here changes the arithmetic bins in Lean or identifies the absolute shtuka.
