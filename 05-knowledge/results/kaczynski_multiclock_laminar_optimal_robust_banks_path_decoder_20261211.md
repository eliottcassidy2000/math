# Minimum robust phase banks on laminar prime layers, and direct cut decoding

2026-12-11. [Shannon's prime-layer phase code](shannon_multiclock_phase_gluing_prime_layer_cut_code_20261211.md) can encode set cover in general. When the observed prime-power vertex sets form a laminar family the **exact minimum number of reports** is simpler, even with adversarial repair. Repeated reports are allowed and count as distinct symbols; every pair of clocks is available. The same opening note's distance also comes with a constructive decoder below.

## Exact robust number for laminar layers

Collapse duplicate prime-layer sets and omit singletons. For a remaining set S, split S into its maximal strict sublayer sets plus its undistributed singleton vertices. Let b_S be the number of resulting blocks. For prescribed connectivity κ≥1 in each nonsingleton layer, the minimum report count is

    Σ_S f_κ(b_S),       f₁(b)=b−1,    f_κ(b)=ceil(κ b/2) for κ≥2.

Thus κ=1 for ordinary unique gluing and κ=2t+1 for t-error correction. The terms also apply to disjoint maximal layers; no report between different maximal layers is needed.

For each S contract each of its child blocks. The reports internal to S which join distinct child blocks must make the contracted multigraph κ-edge-connected, as every block-union cut is also a cut of S. Such reports are charged to S alone, so total reports are at least the displayed sum. For the converse place a minimum κ-edge-connected multigraph on the b_S contracted blocks and realize each edge by any two representatives in its endpoint blocks, using independent extra reports for duplicates. Process bottom-up. A cut splitting any child already has κ internal reports there; a cut not doing so is handled by the newly placed block multigraph. This gives all constraints with no cross-layer loss.

The elementary multigraph minimum follows from connectedness for κ=1 and from summing degree lower bounds for κ≥2. Here are constructions hitting the latter bound. For κ=2q use q copies of a cyclic spanning cycle (the two-vertex cycle has two parallel edges). For odd κ=2q+1, q≥1, add an antipodal matching when b is even. Every proper cyclic interval has an antipodal chord exiting, while all noninterval cuts already cross at least 4q cycle copies. When b is odd, use the antipodal matching on a cyclic (b+1)-set and identify two adjacent vertices to get ceil(b/2) extra edges: every proper interval in the b-cycle lifts to a proper interval in the larger cycle and therefore still has a crossing chord. These constructions prove attainment including b=2 separately by parallel reports.

For example when all clocks are p-powers of distinct exponents, each added level brings one new vertex to the existing core. The minimum robust count is κ(n−1), and independent κ-fold stars to the largest clock attain it. For equal periods, one layer needs only ceil(κ n/2) at κ≥2, so repeating an entire tree is unnecessary.

## Direct decoding at the sharp cut threshold

The following decoder does not require laminarity. At each prime choose once a root vertex r_p of maximum exponent, so it lies in every p-layer. For vertex i of exponent e≥1, find 2t+1 edge-disjoint paths from r_p to i inside the p^e layer (or set its coordinate to zero when i=r_p). Modulo p^e each path sum of signed reports telescopes to x_i−x_(r_p). At most t paths can use corrupted symbols, so strict majority yields the exact relative residue. Repeat at each vertex's own exponent, not one digit at a time. CRT on these recovered residues then produces the complete phase class modulo common translation; the separate prime reference choices are compatible because one common integer has the requested p-components modulo each maximal p-power. This gives polynomial-time exact decoding by ordinary integral flows, and recomputation of the implied report vector locates the bad symbols.

For positive integer change costs, use capacities equal to those costs on the reports and 2t+1 units of flow. At most t units can traverse altered edges when their total change cost is ≤t; the same majority proof works. Known erased edges may be removed first and cuts recomputed. Shannon's weighted minimum cut gives the matching impossibility whenever the relevant cut condition fails. These are exact gluing and repair statements for reported residues, not a Rule 30 realization theorem.
