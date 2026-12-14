# Arbitrary sparse ternary radical erasures are an interval matching problem

This follows the [consecutive-band theorem](https://github.com/eliottcassidy2000/math/blob/2654e90b8eb2e76d8816f908ef2697ee56ed8948/research/artin_erased_radical_band_all_primes_sharp_arity_20261214.md), but keeps the exact pattern of surviving depths. It concerns finite marked F₃-vector-group sets of equal total size. It neither assumes transitivity nor computes an absolute shtuka.

**Theorem.** For E=(F₃)^r let K⊆{1,…,2r} be kept radical depths. Join each coefficient index h=0,…,r−1 to each kept depth d with **h+1≤d≤2h+2**. The dimension of the space of orbit-histogram differences invisible to K is exactly r minus the maximum matching size in this interval graph. If that dimension is positive, an equal-size pair of actual finite E-sets with different histograms attains invisibility; if it is zero, the histogram is determined. The entire test can be performed by taking h in increasing order and greedily matching the smallest unused surviving depth in its interval.

## From augmented orbit counts to paths

Let O(t) be the difference of the orbit-size polynomials, coefficient of t^j counting signed p^j-orbits. Equal total size implies O(3)=0. Write

    O(t) = (t−3) sum_(h=0)^(r−1) c_h (t−1)^h.

An orbit of dimension j has graded radical dimensions encoded by (1+z+z²)^j. Consequently the differences R_d in total radical rank at depth d satisfy

    sum_(d≥1) R_d z^(d−1) = O(1+z+z²)/(z−1)
                         = (2+z) sum_h c_h [z(1+z)]^h.

Use a directed lattice with time coordinate x. From x<0 edges stay at the same height or rise by one, each of weight one. From x=0 to x=1 use weight two for a level step and weight one for a rise. The coefficient of c_h in R_d is the path sum from (−h,h) to (1,d−1).

For any selected columns h_i and rows d_i, in increasing order, the minor is nonnegative and is positive exactly when each h_i+1≤d_i≤2h_i+2. Indeed the [nonintersecting path determinant](https://www.sciencedirect.com/science/article/pii/0001870885901215) cancels crossing path families by exchanging their suffixes at a first shared vertex. Sources with larger h start earlier and strictly above smaller h at their starting times. Thus a disjoint family can only match the ordered sinks. When all intervals permit the ordered assignment, the late-rise paths have height max(h_i,d_i−2+x) at every time x along the path, including the weighted last step. These heights are strictly ordered wherever two paths coexist. This supplies at least one positive term.

Any partial matching can be made order-preserving by uncrossing: both endpoints of the intervals strictly increase with h. It follows that the largest positive minor size is exactly matching size. Greedy matching follows by the same exchange argument: the smallest available depth in a current interval can replace a larger current or later assignment without reducing size. Finally, an invisible rational nonzero vector can be scaled so O has integer coefficients. For each exponent k, choose any subgroup of E of codimension k and put the indicated orbit multiplicity in the positive or negative part separately. Equal size follows from O(3)=0. This last step does not assert agreement of named fixed marks.

## Sharp puncture threshold

Suppose depths 1,…,j−1 are protected, 1≤j≤r. Those triangular reads force c_0,…,c_(j−2)=0. Among the remaining columns each interval has length at least j+1, and each successive chosen interval contributes at least two new depths to their union (its upper endpoint increases by at least two, and its length is at least two). Thus the union of s columns has size at least j+2s−1. Hall failure on s columns requires deleting at least j+s depths. Consequently:

* Every set of at most j erased depths preserves recovery.
* The only cardinality-(j+1) erasure pattern that can fail is the full first interval {j,…,2j}, attained by c_(j−1) alone. If j>r, the protected prefix already determines the histogram.
* For a nonconsecutive example with r≥3, erase {2,4,5,6}. The polynomial (t−3)[2(t−1)−3(t−1)²] has rank difference polynomial 4z−13z³−12z⁴−3z⁵ (depths 2,4,5,6), so this explicit equal-size pair uses 168 points per side. At r≥4, the same-size erasure {3,5,6,8} is recoverable: match 1,2,4,7 to the first four columns and 2h+1 to the remaining columns.

## Scope and checks

Checked all 21,844 kept-depth masks through r=7: interval matching and modular rank mod 1,000,003 agree throughout. The proof, not that finite check, gives rational rank in every dimension. For larger odd primes the naive analogous coefficient matrix need not have nonnegative minors: at p=5 columns (0,1,2,3) and degrees (1,3,4,5) of ((B−5)/(z−1))(B−1)^h give determinant −670, B=1+z+⋯+z⁴. This obstructs the same positivity proof, not necessarily the mere matching-rank formula at p=5.

**Next.** Add named tuple marks or averaged return reads to the same sparse-erasure problem. The planar criterion here is exact before those extra observations.
