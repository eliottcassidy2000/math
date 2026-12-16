# Five integer blocks control the whole six-mask trade fan

The [four-slope frontier](https://github.com/eliottcassidy2000/math/blob/9444123a8987c74d1aaa3de1f35a98ad80db8c6d/research/collatz-widened-six-mask-exchange-four-slope-frontier.md) gives a leading cost for a prescribed width and trade count. There is an exact structural answer to the endpoint-repair question: **five reusable integer blocks and finitely many base repairs suffice for every (D,T)**. In each open slope sector, the residual above the rounded cut is eventually constant on each coset of an explicit two-generator lattice, away from finite-width strips along the sector boundaries. On the strips it is eventually constant on each parallel lattice ray. This does not assert that the eventual residual is zero, compute the base repairs, or give a minimal period.

The stock definition extends formally to any integer D≥1 in the affine count model. Statements about genuine widened merger histories are restricted to D=4^h. Blocks can be concatenated in the inventory model without requiring the intermediate D to be a power of four; the grouped CRT lift is applied only to the final genuine width.

## The blocks

Write Q=9,513,504. The five full integer vertex certificates of the source are already verified at width Q; reading off their trade and purchase counts gives

| Boundary t | ΔD | ΔT | Δ centers |
|--:|--:|--:|--:|
| −14 | 9,513,504 | −133,189,056 | 3,160,127,520 |
| 15/91 | 9,513,504 | 1,568,160 | 3,092,748,912 |
| 13249/3003 | 9,513,504 | 41,972,832 | 3,112,951,248 |
| 28297/6006 | 9,513,504 | 44,822,448 | 3,115,800,864 |
| 10 | 9,513,504 | 95,135,040 | 3,216,426,048 |

The exact stock count of every center type (including mandatory membership) has a width-Q increment equal to Q times its density. To see this, in normalized coordinates subtract the integer part of DM/242 as in the [exact half-open census](https://github.com/eliottcassidy2000/math/blob/3d645c531022052e41affeea50977c6351d403c7/research/collatz-widened-center-cut-sharp-slope-and-new-integer-optima.md). Work on D modulo 242, which Q preserves. Endpoint ordering is stable. Each exact denominator count is a finite signed sum of grid counts ceil(g u(D))−ceil(g l(D)), and the rational endpoint slopes have denominator dividing Q. On shifting D by Q the ceilings change by integers, giving the asserted increment for each type separately, not just for the summed stock or prices. Both rails have the same limiting stocks by reflection. Therefore adding any row in the table to a feasible inventory preserves availability of every type and adds exactly the prescribed read quotas. It does not reuse products.

## Interior and boundary corrections

Fix one of the four sectors. Its two adjacent boundary vectors g₀,g₁ from the table span a full-rank lattice Λ in the (D,T) plane. In any coset, write the lattice points in the sector as b+n g₀+m g₁ with n,m≥0, choosing b in the half-open fundamental parallelogram. Discard a possible zero-width origin. Let L be the affine frontier's linear expression in (D,T) on this sector, and define the defect by
```
defect = true_integer_cost − ceil(L(D,T)).
```
The asymptotic lower and upper bounds from the four-slope proof (or the same bounded rounding argument at formal widths) keep the defect within a fixed finite integer interval. Each boundary increment adds exactly its L value, an integer, so the defect cannot increase when either n or m is increased. The minimum defect attained on the coset is consequently reached on an entire upper-right quadrant: pick any point where that integer minimum occurs. Along each of the finitely many remaining horizontal or vertical strip indices the defect is a bounded monotone integer sequence, and eventually stabilizes. This gives the claimed form on genuine widths as well.

More strongly, for each permitted defect value, the points with defect at most that value form an upward-closed subset of N². Dickson's lemma gives finitely many minimal points. Take an optimal inventory at each of these generator points as the base repairs. Every optimal cost in the coset is then realized by one of those base repairs plus only the two adjacent boundary blocks. There are finitely many cosets and sectors. This proves existence of a finite template set; it does not bound the number of templates by five.

A formal algorithm for extracting the templates is available without searching unbounded widths one by one: for each coset the supplies are affine in n,m, so feasibility at any proposed defect is an integer linear system in the center-type multiplicities. Its upward-closed set and minimal points are definable in Presburger arithmetic by existential feasibility and exclusion of smaller feasible points. That is a finite reduction, not a claim of practical running time.

This concerns the grouped-center objective for the six-mask exchange, not square-root aperture or Collatz descent.
