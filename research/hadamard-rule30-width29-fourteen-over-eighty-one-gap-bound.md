# Width-29 Rule 30 gap ceiling: 14/81

Conditional on center alternation, a width-29 strip with arbitrary initial state and free exterior satisfies **81K−14m≤469** on every complete gap interval. Here K counts three-zero gaps and m counts all complete gaps. The resulting ceiling 14/81 improves the [width-28 ceiling 11/63](https://github.com/eliottcassidy2000/math/blob/8ee09f5cfd83307c7c9ab76e96d0a4e0d9a1880a/research/rule30-width28-eleven-over-sixty-three-gap-ceiling.md). The final maximizing walk is a result of the finite relaxation, not an actual width-29 trajectory.

Start with the width-28 11/63 graph, then intersect the independently checked factors `3411341134244141341113424` (width 27) and `41134111341411134113411` (width 29) from [the shifted-prefix tests](https://github.com/eliottcassidy2000/math/blob/711a7d12cbd031aa3d3716258c327efc40826170/research/hadamard-rule30-width29-73-sample-cut.md). This keeps 28,336 states and one 63-edge critical cycle. The four further cuts are listed below; all were checked with `hybrid(29,word,0,32,failure)`, with each projected prefix restored to 79,040 full-width starts. The listed factors already include the indicated stopping sample when closed by a terminal mark.

| Periodic candidate | First failure | Forbidden factor | Last six bank sizes |
|---|---:|---|---|
| `411341113414111341113414111341113414111341113414134111342441413` | 158 | `41134111341411134111341411134111341411134111341413` | 10071, 3746, 4395, 2778, 3188, 0 |
| `4113411134141113411134141113414134111342441413` | 106 | `411341113414111341113414111341413` | 15679, 5315, 5966, 6759, 7695, 0 |
| `411341113414111341113414111341134113424414111341113414134111342441413` | 110 | `41134111341411134111341411134113411` | 7215, 8219, 9551, 2442, 2759, 0 |
| `411341113414111341113414111341113414111341113414111341113414134111342441413` | 195 | `41134111341411134111341411134111341411134111341411134111341413` | 10071, 3746, 4395, 2778, 3188, 0 |

The four intersections leave 28,330 states, 49,519 edges. Use the previous integer potential routine `audit(J,14,81,0)`: the maximum potential is 469 and the tight recurrent core has 107 edges. Every edge inequality is checked and the bound follows by summing along a walk. One maximizing word is `411341113414111341113414111341411134141341134113424414111341113414134111342441413`. The next check should test this and any other critical cycles against the actual width-29 strip, without assuming a settled initial bank. This is not a singleton prize claim.
