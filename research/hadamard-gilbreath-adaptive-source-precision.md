# Varying source precision reduces the wall-free Gilbreath interior bank to 323 bits

Keep the first 8,192 half-gaps, each gap's parity, and for each gap its upper bound rounded up to the next power of two and capped at 36. Change the residue precision depending on the reported cap, rather than using one modulus everywhere. At caps 1 or 2, parity fixes the value. At caps 4 or 8 allow source reads through mod 8. At caps 16 and above allow source reads through mod 16. Query a bit only when it separates the current support; when more than one bit can do so, choose the most balanced split (break ties at the lower bit).

With six-level shared cones and off-wall precision up to mod 16, this certifies every finite wall bound, with no wall queries and the same full binary reset at row 64. It needs **11,254 additional source bits and 323 off-wall bits**, for **11,577 bits beyond source parity and supplied caps**. The last interior query is at depth 23.

| Source precision (all models share the supplied caps and parities) | Additional source bits | Additional off-wall bits | Total beyond parity and caps |
|---|---:|---:|---:|
| Up to mod 8 at all caps, six-level cones | 9,829 | 3,900 | 13,729 |
| Cap-dependent mod 8 or mod 16, six-level cones | 11,254 | 323 | **11,577** |
| Parity alone at the source, ten-level cones | 0 | 15,833 | 15,833 |

The third row means no source residue beyond parity, **not** no source information: the rounded caps remain mandatory inputs. All rows keep exact admissible domains, share every value within a depth-limited cone, and query only bits that distinguish surviving candidates. The calculation does not assert that the selected precision policy is optimal. Even in the last row, the interior bits are measured rather than derived from prime structure.

See the [cone proof](./hadamard-gilbreath-shared-cones-binary-reset.md) for the exact recurrence and stopping argument, and [standalone replay](../04-computation/hadamard_gilbreath_adaptive_source_precision.js) for the three certified alternatives.
