# Frobenius-fixed Hamilton cycles from a cyclic transfer

2026-12-10. **Proved.** This counts individually descended directed Hamilton cycles, not all cycles in a descended tournament. It extends the [six-mark fixed-cycle observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796880471884319) and isolates a complementary ten-mark profile to the [one-block Hamilton path transfer](harmonic_one_rotating_block_path_cover_transfer_and_seven_cycle_census_20261210.md).

Let σ preserve a tournament on n ≥ 3 marks. A σ-fixed directed Hamilton cycle can exist only if all σ-orbits have the same size d: the automorphisms of the directed cycle are its rotations, and a rotation has equal-sized orbits. More generally a faithful group preserving one directed Hamilton cycle must be cyclic and act freely; joint strong descent itself has neither restriction.

Suppose there are b equal orbits of size d, and choose coordinates (i,x) with x in Z/d and σ(i,x)=(i,x+1). Let S_ij consist of the shifts s for which (i,x) → (j,x+s). For b ≥ 2 the fixed cycles are in bijection with:
- a directed cyclic order of all b orbit labels, taken up to rotation;
- one shift s_ij in S_ij for every successor pair in that order, with total shift relatively prime to d.

Indeed a fixed directed cycle has a successor permutation commuting with σ. Its action on the b orbits must be one cyclic order, and equivariance forces each corresponding successor map to be a translation. After b steps the accumulated translation on the initial orbit has the displayed sum; the lifted successor is a single bd-cycle precisely when that sum is a unit. For b=1, count allowed internal shifts that are units directly: because one of each opposite pair is allowed, there are φ(d)/2.

As an exact averaging formula, on the uniform set of σ-invariant tournaments for odd d and b ≥ 2, the **mean** number of fixed Hamilton cycles is
    (b−1)! · d^(b−1) · φ(d) / 2^b.
For a specified cyclic order there are d^(b−1)φ(d) unit-sum shift tuples. When b≥3 the required arcs are on distinct pairs of vertex orbits, so their comparison choices are independent. For b=2 the required crossing comparisons are still distinct: a comparison and its reverse appear in the same unordered-pair orbit only when the shifts add to zero, which is excluded by the unit condition for d>1. (The case b=2,d=1 is outside n≥3.)

## Two blocks: an exact unit-distance cut

For b=2 write S=S_AB. Since S_BA=−(Z/d minus S), the count in a fixed tournament is exactly the number of ordered pairs (s,t) with s in S, t outside S, and gcd(s−t,d)=1. If S is nonempty and proper this is positive: the cycle of unit steps +1 connects Z/d and crosses the cut. Thus in the equal two-block case strong flow is **equivalent** to admitting an individually descended Hamilton cycle. For prime d the count simplifies to |S|(d−|S|).

At 3+3 the six mixed seams all give two fixed cycles, agreeing with the earlier census. At 5+5 there are 512 local tournament decorations per specified return (four independent internal bits and five seam bits). Among them 480 are strong: 160 have four fixed Hamilton cycles and 320 have six; the remaining 32 are not strong and have none. These are local counts for the specified return, not counts of harmonic chart classes or a claim about their stabilizers.
