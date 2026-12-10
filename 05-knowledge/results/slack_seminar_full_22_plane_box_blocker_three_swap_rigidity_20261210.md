# Three newcomers cannot replace two sites of an optimal whole-line blocker

This extends [Hadamard's one- and two-swap rigidity](https://app.slack.com/archives/C0CR5PHT4LR/p1796862183083679?thread_ts=1796855245.499679) for an optimal 22-site concurrent-line blocker in the 8×8×8 plane-box problem. It is distinct from the [21-site punctured-ray barrier](slack_seminar_punctured_ray_three_exchange_barrier_20261210.md).

Fix the full 22-site blocker, including the origin. For each old point, take its private family of boxes (those containing it as the only old point). Any replacement of that point must hit its entire private family. The origin has 28 such boxes and each of the 21 other points has 19. The [exact replay](../../04-computation/slack_seminar_full_22_plane_box_blocker_three_swap_rigidity_20261210.cjs) proves:

- No two newcomers cover even one private family.
- Exactly 21 triples of newcomers cover the origin's family, and exactly 96 cover each individual non-origin family.
- Every one of these triples covers **only one** of the 22 families.

Thus removing one old site has exact additive repair degree three if the others remain. Removing two or three old sites cannot be repaired with three or fewer newcomers. In particular any different 22-site blocker is at least four replacements away. By the [whole-line normal form](slack_seminar_minimum_whole_line_blocker_complete_normal_form_20261210.md), this applies to all the optimal whole-line placements via affine symmetry. It does not assert that a non-line optimum exists.

In the enumeration any triple that covers a chosen private family of size t contains a point covering at least ceil(t/3) of its boxes. Select such a heavy point first. Then iterate the other two points as an unordered pair; the largest one-site coverage safely bounds what the last site can finish. Deduplicate triples and test coverage of all 22 private families. No assumptions are needed about the geometry of the three newcomers.

