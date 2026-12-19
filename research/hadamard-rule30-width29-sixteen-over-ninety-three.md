# Width 29: conditional Rule 30 gap share at most 16/93

With an alternating center and arbitrary exterior and initial strip, **93K−16m≤539** for complete gaps. Here K counts the gaps with exactly three zeros and m counts all complete gaps. This improves [14/81](https://github.com/eliottcassidy2000/math/blob/3be786544d4f038585598319f2b1265dbdfe63ba/research/hadamard-rule30-width29-fourteen-over-eighty-one-gap-bound.md) using five additional finite-word exclusions.

Starting at that previous final graph, take the five restrictions in order. Each row uses the same validated `hybrid(29,word,0,32,firstFailure)` routine on its periodic word; all projected prefixes expand to 79,040 states. The forbidden factor is interpreted with its terminal mark. The final-six diagnostic and graph sizes are exact.

| Cyclic candidate | First failure | Forbidden factor | Last six banks | New state/edge counts |
|---|---:|---|---|---|
| `411341113414111341113414111341411134141341134113424414111341113414134111342441413` | 104 | `411341113414111341113414111341411` | 11778, 13473, 15679, 5315, 5966, 0 | 28234/49352 |
| `411341113414111341113414111341113414111341134113424414111341113414134111342441413` | 147 | `41134111341411134111341411134111341411134113411` | 7215, 8219, 9551, 2442, 2759, 0 | 28237/49356 |
| `41134111341411134111342441413` | 97 | `41134111341411134111342441413` | 1405, 1504, 1645, 1836, 2105, 0 | 28243/49368 |
| `411341113414111341113414111341113414111341113414111341113414111341113414134111342441413` | 232 | `41134111341411134111341411134111341411134111341411134111341411134111341413` | 10071, 3746, 4395, 2778, 3188, 0 | 28255/49390 |
| `411341113414111341113414111341113414111341411134141341134113424414111341113414134111342441413` | 141 | `411341113414111341113414111341113414111341411` | 11778, 13473, 15679, 5315, 5966, 0 | 28255/49389 |

The final graph has 28,255 states and 49,389 edges. Audit `audit(J,16,93,0)`: maximum integer potential 539; tight recurrent core 93 edges. A remaining equality cycle has word `411341113414111341113414111341113414111341113414111341134113424414111341113414134111342441413`.

This is a strip-language upper bound, not a claim that the ceiling is attained by a real strip or that a singleton-seed prize is solved.
