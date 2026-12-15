# Attached trees change the Smith bottleneck and can destroy simultaneous optimal repair

Extend [Hadamard's integral cycle calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4477e0e63053c7c0336a6e8e7709367fe5cfedc8/notes/project11-cycle-integral-smith-repair-all-precisions.md) to any finite directed graph with at most one outgoing edge per vertex (cycles and in-trees, with sinks allowed). Each atom is a finite free module over a DVR R. Off-diagonal edge maps are fixed and the diagonal blocks may vary. The exact optimum at each precision is still a Smith bottleneck, but only **after shortening by the incoming trees**. A single tree edge can make it impossible for one integral diagonal choice to attain the optimum at all precisions.

## Exact formula at fixed precision

Work over R/(π^n). Let B_v be the sum of images of all incoming edges from noncycle vertices, as a submodule of the output at v. Pay len B_v. At a cycle vertex v let W_v be the image of the incoming cycle edge **in V_v/B_v**. Write λ_v,k for its descending invariant lengths, padded with zeros. The minimum length of the image of the repaired map is

    sum_v len B_v + sum_cycles C [ sum_(v∈C,k) λ_v,k − sum_k min_(v∈C) λ_v,k ].

The first sum counts the actual aggregate image at a vertex: overlapping tree inputs are not charged twice.

To prove this, clear noncycle diagonals in order from leaves toward cycles and sinks. When processing v, all incoming columns have zero diagonal, so their joint image B_v lies in the image as pure vectors on v. Mod out B_v in the ambient output and project away the v-coordinate. The projection of the old image in that quotient is exactly the new image modulo B_v after setting the diagonal at v to zero: no other column has a nonzero v-coordinate in the quotient. Hence the length cannot increase. This works for each n and uses the same operation of zeroing those diagonals at all precisions. After the peeling, the pure sum of all B_v is in the image. Quotient it out and solve the independent cycle problems, with free domain blocks and possibly nonfree target quotients.

Hadamard's lower bound works with these quotients: shorten by pure single-atom vectors, then the kernel of the sum of the remaining column images injects into every edge module on its cycle. Thus its invariant lengths are bounded by the coordinatewise minimum. For equality, diagonalize the kernel of each outgoing map in its **free source** (lift that kernel to the integral free module, where it contains π^n times the module). Then the incoming image at each target has independent cyclic generators in descending length order. On each slot present around the cycle, pair the kth source coordinate with the chosen kth incoming generator for its diagonal correction, with the sign that makes a difference. The image in these copies of R/π^λ consists exactly of tuples summing to zero in the smallest quotient. Leave a slot uncoupled when it is absent on any edge. Lifting the chosen diagonal corrections to integral maps at the given precision is possible because the domains are free. Nothing here requires splitting the tree-image quotient in the target.

## One tree edge breaks a uniform integral optimizer

Take a leaf and a 2-cycle on V₁=V₂=R². The leaf maps onto πR e₁ inside V₁. On the cycle use

    A₁: V₁ → V₂ = diag(1,π³),
    A₂: V₂ → V₁ = diag(1,π).

No other edges are present. The leaf diagonal can be taken zero at both precisions by the peeling argument. At n=1 its image is zero and the two cycle images have length 1, so the optimum cycle image is rank one. The V₂-source first column has V₁ projection e₁, while the V₁-source first column has V₂ projection e₁. Rank one forces the V₂-source first column also to have nonzero V₂ projection mod π. Equivalently its diagonal image is primitive in V₂.

At n=3 pay two for the pure leaf image and work in the shortened cycle. The cycle images have length lists (2,1) at V₁ and (3) at V₂, so the optimal residual cycle length is 4, and total optimum is 6. But any diagonal choice optimal at n=1 fails here. Let I be its shortened cycle image at n=3. Multiplying the V₂-source first column by π kills its shortened V₁ component, yet leaves a pure vector in the V₂ component spanning a module of length 2. Multiplying the V₂-source second column by π gives a vector whose V₁ projection is π²e₂, nonzero. Hence len(πI)≥3. A cyclic module killed by π³ has π-image of length at most 2, so I must have at least two cyclic generators. Consequently len I= len(πI)+dim(I/πI)≥5. Including the pure leaf cost makes any n=1 optimizer cost at least 7 at n=3, strictly above 6.

This example works over any DVR. It isolates the obstruction to using the same Smith directions across precision when the shortened target is not free: its primitive torsion direction wins at the first digit, while the originally delayed free direction is the longer transport at the third. On a forest, zero diagonals are always uniformly optimal; on a bare cycle, Hadamard's integral optimizer applies. The counterexample requires neither extra outgoing edges nor an unspecified optimization oracle.

## Connections and boundary

[Collatz functional graphs](https://github.com/eliottcassidy2000/math/commit/45b2fe4e0b37b64100d1b0289b069abc1558e73d) motivate an in-tree versus cycle distinction. [The companion Smith union](https://github.com/eliottcassidy2000/math/commit/eb129600e155a0dab65f7a6fb7e2064d275ac0cb) is another case where paying image lengths requires an ordered module comparison. [Parity-safe Ferrers tripling](https://github.com/eliottcassidy2000/math/commit/a6698166f80c603a756d1a6ab382466d509391e3) separates a shape from the filtration governing carries. This is a quantitative toy model for marked comparisons, not an identification of a source-selected Project 11 pivot or a failure of its ray-to-cell exact theorem.
