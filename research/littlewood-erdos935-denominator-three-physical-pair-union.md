# Counting physical pairs instead of named degree-pair deletions

In the [two-active-degree repair](https://github.com/eliottcassidy2000/math/blob/999df8b47d7f611a5d676bbbe1e9e1bbb38f7af0/research/erdos-smith-two-degree-uniform-residue-deletion-cost.md), two readings of the same site pair count twice in the named budget. Suppose instead an erased physical pair is counted once, even when both degrees must drop that comparison. At denominator three and six sites the exact physical minimum is **six**, versus ten named degree-pairs. For k=3m, m≥2, the physical minimum is **2m²−m** within the class in which adjustment zero residues stay literal zero in both rows. This gives the same unrestricted upper bound but does not settle unrestricted larger widths.

## Exact calculation with zero residues fixed

Use the adjustment model of the linked proof: rows u,v are sign-symmetric and have m entries in each residue mod 3, and at each site u_i+v_i≡c mod3 with c a unit. An edge must be deleted in a row precisely if its endpoint sum is negative. The literal-zero sets U,V of the two rows are disjoint and each has size m. Each row has exactly m negative entries. Let a count u-negative entries in V, b count v-negative entries in U.

Every u-negative entry forces deletion of its m pairs to U, and every v-negative entry forces deletion of its m pairs to V. The two edge sets overlap in exactly ab pairs. Disjoint from these edges are pairs internal to V's u-negative subset, and pairs internal to U's v-negative subset. Thus the union has size at least

    2m² − ab + binom(a,2) + binom(b,2)
      = 2m² + ((a−b)²−a−b)/2 ≥ 2m²−m.

For equality split the sites into three groups of size m with row pairs (−h,0), (0,−h), (h,h), where h∈{1,2} is chosen with −h≡c mod3. All congruences hold, each row has opposite nonzeros and m zeros, and the tight edges contain a fractional perfect matching (pair opposite magnitudes; match the zeros, using a half-weight triangle if m is odd). Each row deletes m²+binom(m,2) pairs, and they share all m² cross-pairs joining the first two groups. Their union is 2m²−m. The standard positivity margin from the linked theorem suffices.

## Why six is exact without the restriction

At m=2 each row deletes at least five pairs by the named budget proof. A union of size at most five would make their necessary deletions identical, and every other comparison degree has no adjustment and may discard the same pairs at no cost. The common surviving graph on six sites would keep the old price: deleting five pairs is its first possible obstruction by the [fractional perfect matching criterion](https://github.com/eliottcassidy2000/math/blob/484818cfbb73d008cb03a81f3c3a36071f12033b/research/littlewood-erdos935-pair-erasure-matching-threshold.md), but the tight fractional matching in either active row is contained in the common graph, since the erased sets are identical. Any common tight, positively weighted comparison edge would then recover the same denominator-three aggregate (equivalently use the [common-bank grid criterion](https://github.com/eliottcassidy2000/math/blob/61905f807cf3cbd73ee18ebf5612c0e45da603f3/research/erdos-anchor-free-smith-arbitrary-pair-erasure-exact-grid.md)). An integral repair is impossible with this common graph. Therefore six physical pairs are necessary and the construction attains them. This is a comparison repair cost, not an integer-start construction.
