# Near the fault ceiling, every pair of fair omissions collides on Petersen

December 18, 2026. Continue the [grouped-check fault model](https://github.com/eliottcassidy2000/math/blob/f19720341afc48953acf3fbeb11673336797472b/research/project-zeros-petersen-grouped-check-type-fault-ceiling.md), but require each Boolean check to split the ten rows 5–5. Complementary polarities count as one type. Copies of the same Boolean check do not add an independent report. The original five or six physical readings are kept separate from the added checks, as in that model. These are exact distances for row identification, not a claim about actual arithmetic sensors.

There are 126 possible fair added checks. Using them all contributes 70 to each named pair's distance. With all six old signs present, the ceiling is 72. If the old balance sign is punctured, it is 71. The exact numbers of distinct added checks near the ceilings are:

| target distance | full six-sign register | punctured five-sign register |
|---:|---:|---:|
| 72 | 126 | impossible |
| 71 | 125 | 126 |
| 70 | 120 | 121 |
| 69 | 119 | 120 |

In particular one unit below the full ceiling permits only one omission, not one per short-pair direction.

## The key overlap in the full short-pair graph

Two balanced cuts of Petersen always cross a common edge. To see this, write their intersection sizes in the four Boolean classes as a,5−a,5−a,a. Complement one cut if needed to make a≤2. If they share no crossing edge, the two opposite classes of size at least three are anticomplete. But no two disjoint triples in Petersen are anticomplete: every three vertices have at least five external neighbors. For a three-vertex path, its five external incidences are all distinct (adjacent sites have no common neighbor; the two endpoints share only the middle). For a triple with one edge, the seven external incidences have at most two pairwise coincidences, since only the two nonedges contribute one common neighbor each. For an independent triple, the nine incidences have at most three pairwise coincidences. A triangle is impossible. Thus outside any triple at most two vertices are not adjacent to it.

At full target 71 the 15 distance-two pairs can each lose only one report. Every pair of omissions violates that condition, but one omission is always allowed. With target 72 every nontrivial cut crosses a short-pair edge, so none can be omitted. After puncturing, every balanced cut crosses at least one of the five distance-one spokes: otherwise its five-vertex shore would be a union of their two-vertex blocks. This proves the punctured ceiling requires all 126.

## The other three entries by pair counting

Every omitted fair cut removes distance 25 in total over the 45 pairs. The full six physical columns contribute 150 in total; the punctured five contribute 125. For target d, the number of omissions is at most floor((45(70−d)+150)/25) in the full case, and the same with 125 in the punctured case. At full d=70 omit the six check types equal to the six physical columns (they are distinct); their lost distances equal the old physical contribution. At full d=69 omit those six plus any other check. At punctured d=70 omit just the five retained physical types. At punctured d=69 omit all six original types, including the missing one. All four examples realize the respective upper bound on omissions.

The 70 contribution follows directly by choosing the other four vertices on the side containing one given vertex and not its rival: binom(8,4)=70. The [Petersen short-pair observer](https://github.com/eliottcassidy2000/math/blob/3dcb74190f4f0728ee372f23a72d2dfe4dcec354/research/project-zeros-five-flag-petersen-exact-repair-observer.md) supplies the graph and spokes; the [full-symmetry cut budget](https://github.com/eliottcassidy2000/math/blob/3ab6e7f26227409288d965be7b0aa66291b07f92/research/cauchy-petersen-fair-checks-full-s5-orbit-budget.md) motivates tracking balanced splits rather than arbitrary checks; and the [physical comparison model](https://github.com/eliottcassidy2000/math/blob/856ec57a1c91aaf8eee814cca7daac17b15de375/research/moore-physical-cut-one-lie-exact-petersen-budget.md) separates a grouped fault from independent remeasurement. The overlap was independently verified on all 7,875 pairs of fair cut types.
