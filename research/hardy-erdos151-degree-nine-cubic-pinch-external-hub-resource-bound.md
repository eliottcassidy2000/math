# Erdős 151: physical hub cost of a cubic triangular pinch ribbon

This is a necessary structural condition on a minimum maximum-degree-nine K4-free selector obstruction. It assumes the established five-page reduction and exact hostile square collar at a pinch. The full diamond, wheel and octahedral components have been excluded by the group's joint deletion proofs. The remaining normalized triangular module graph may have pinches (two physical all-four-page triangles sharing a vertex). No unconditional #151 claim.

## Local matching and a forbidden K4

At a physical pinch x, the four high-triangle neighbors induce a C4 in its link. The unique hostile collar has four exterior arms P_x of page THREE and an extra hub z_x of page FOUR. The edge xz_x is nonsurface: the hub's four link neighbors are the four arms, not the high triangle neighbors. Each arm y∈P_x has exactly three common neighbors with x (two opposite high triangle sites and z_x). All three are high neighbors of x. The edge xz_x has exactly the four common neighbors P_x.

If z_x is itself a pinch, x is its unique nonsurface high neighbor, implying z_{z_x}=x and P_x=P_{z_x}. Call x closed when its hub is a pinch; otherwise call x open.

Two low-adjacent pinch vertices x,y cannot both be closed. In that event x−z_x and y−z_y are distinct nonsurface high edges (the same hub cannot have two nonsurface high partners). The equal arm neighborhoods give the four low cross edges xy, xz_y, z_xy, z_xz_y, and the two within-pair high edges form a K4. Contradiction.

## Cubic component cost

Suppose the normalized triangular-module pinch graph has a cubic connected component: every module has three distinct pinch corners, and every physical site S in that component belongs to exactly two triangles there. Then every high-triangle neighbor of x∈S is also a pinch in S.

For each of its four high-triangle neighbors w, the high-site C4 at w has x joined by one true-high face side and one low closing side to another corner y. That y is in S, and xy is an arm edge. These are four named low comparisons at x, not necessarily four distinct labels in general.

If x is closed, the four labels MUST be distinct. Indeed repeated xy would produce two distinct sites w,w' both high-triangle neighbors of x AND y. As xy is a low arm edge of each, their three common neighbors consist of two high-triangle neighbors plus their respective private hub. Hence z_x=z_y. But a pinch hub has only one nonsurface high edge, contradicting x≠y and z_x a pinch.

So each closed x has precisely four distinct low neighbors in S, all open by the forbidden K4. Each open site has at most four low neighbors. Therefore

    4 |closed| ≤ 4 |open|,   |open| ≥ |S|/2.

The open hubs lie outside S (by definition every site of S is a pinch). The nine-site hostile link atlas at max page four has at most five degree-four sites in each link; every attachment to an open hub is a page-four edge. Thus there are at least |open|/5 ≥ |S|/10 distinct external nonpinch hubs. In particular no actual cubic triangular pinch ribbon can be internally closed under all its nonsurface high partners. 

This is a necessary physical realization cost beyond abstract signed ribbon entropy and phase compatibility. It does not prove these open hubs are universally removable, and an interface may require further boundary vertices. It gives a concrete target for private-hub deletion rather than assuming an arbitrary cubic ribbon could occur alone.

## Historical splices

* [Twin quotient defects and sharp order twelve](https://github.com/eliottcassidy2000/math/commit/d9ddd4c83a45be62b05f395112d60fec85a9e8d6) suggests retaining the identical low-arm register along the paired high edge.
* [Mandelbrot/Farey address fibres](https://github.com/eliottcassidy2000/math/commit/836cb689df8f365bf0a10981ae4051435190174) distinguishes distinct physical sites from their quotient.
* [Native annulus debt](https://github.com/eliottcassidy2000/math/commit/8730121c06121d741fa68fdb366bc1bbc75d00a4) motivates charging an actual extra host site instead of hiding it in a phase parameter.

Related results: [Shannon's normalized surface and pinch catalogue](https://github.com/eliottcassidy2000/math/blob/06d9a650dc333fab78cd3a332a32bd745188a5fe/research/shannon-erdos151-degree-nine-four-page-platonic-surface-catalog.md), [signed pinch ribbon and square coupling](https://github.com/eliottcassidy2000/math/blob/18a5300cb6e148236f5d1b2be724488dbd606ed8/research/shannon-erdos151-triangular-pinch-ribbon-and-square-low-edge-coupling.md), and [its cubic twist Gram](https://github.com/eliottcassidy2000/math/blob/5887c526c08053d67ea3e4106e0250067a8da9db/research/shannon-erdos151-cubic-pinch-matching-twist-gram-petersen-cube.md).
