# The best thirteen-query risk layout costs 68 under optional full-bank completion

[Euler's 13-query optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1796996943179589) has three weight-five words, and [Euclid's census](https://app.slack.com/archives/C0CR5PHT4LR/p1796996992644869) identifies it as a single affine-chart orbit. Below is a separate weight-enumerator proof of that uniqueness and the exact physical price in [Shannon's optional-link model](shannon_blue_punctured_optional_completion_48_20261211.md) on the seven classified full banks. The minimum is **68 physical tournament vertices**. With the original fixed links and inactive marks left in place it is 72. These statements do not claim a lower bound for arbitrary partially connected circuit banks.

## A five-row weight certificate

For any distinct 13-query rank-five layout of distance at least five, let A_j be its number of words of weight j. Then
```
 Σ_(j≥5) A_j=31,     Σ jA_j=208,     Σ j(j−1)A_j=1248.
```
The two moments count one and two distinct nonzero query columns; such columns are independent over F₂. Require every MacWilliams coefficient ∑ A_j K_i(j)/32 (including A_0=1) to be a nonnegative integer. Restricting A_5≤3 leaves the following five integer rows, indexed by weights 5 through 13. This enumeration only loops over A_5,...,A_10; the three equations then determine A_11,A_12,A_13. The code is included in the [standalone replay](../../03-artifacts/scripts/kaczynski_affine_thirteen_optional_completion_replay_20261211.js).
```
   0 23  0 6 0 1 0 1 0
   0 24  0 3 0 4 0 0 0
   2 14 13 0 0 0 1 1 0
   3 12 12 3 0 0 0 0 1
   3 14 10 0 3 0 0 1 0
```
The first and third cannot contain their listed high weights together: the sum of weights 12 and 10 (respectively 12 and 11) has weight at most 4 (respectively 3). In row two the four weight-ten words must have disjoint three-coordinate complements; otherwise their pairwise difference has weight below six. Their sum then has weight twelve, absent in that row.

For the last row, fix its weight-twelve word u and let c be its unique missing coordinate. Every weight-six word must omit c, since otherwise adding u would give a weight-eight word. Shorten at c. The resulting linear code has dimension four and consists of zero, the all-ones word and fourteen weight-six words. Such a linear code does not exist: use the all-ones word as a first basis row. Fourier orthogonality on the remaining three row bits forces its twelve columns to distribute uniformly over eight patterns (all nonconstant row combinations have weight six), an integer impossibility. Thus the fourth row is the only possibility with at most three weight-five words. Its all-ones word forces the queries into one affine chart. Conversely deleting any three of the 16 chart points gives that fourth row. Affine transformations are transitive on triples of distinct binary affine points, so this is one equivalence class.

## A closed matching test for optional links

For a fixed full bank W and chart c=1, choose the three discarded chart words. On the active core a mark of degree two has just one spare slot. Its occurrence is measured by a nonzero form α in W*: either required edge incident there gives the same form by cycle conservation. A new link can join two spare marks of forms α and β **if and only if α+β=c**. Indeed the chart and use conditions are c=α=β=1. Unless this system is inconsistent, it has at least four solutions among the 16 chart words, so cannot be eliminated by just three omissions. With c,α,β all nonzero, the only inconsistent relation is exactly c+α+β=0. Repeated sharing along a required link remains allowed as in Shannon's model.

This reduces exact completion to an ordinary maximum matching on spare marks with the stated compatibility edges. First remove inactive marks/links. A nonloop core edge stays direct when none of the 13 retained words sees it as a chord, subject to at most one direct edge per parallel class. It is never cheaper to add an unnecessary subdivision: inserting one mark on a required link increases the base cost by four vertices, and its one new spare slot can increase the matching size by at most one, while compatibilities between all surviving old spare marks cannot increase. Loops have the two obligatory internal marks. Thus it suffices to enumerate choices of a direct edge in each parallel class and find the matching for those minimal stretches. The replay loops over the 31 affine charts per retained bank and the 560 omission triples per chart.

The resulting optional-completion costs in Shannon's core order, Petersen first, are
```
                      68,70,68,68,76,68,68 .
```
For example, Petersen guard mask 21, chart mask 1, retains
```
  7,15,17,19,25,27,37,39,45,47,49,51,59 .
```
Stretch core edges 1,2,3,5,6,7,9,11,12,13,14, introducing marks in that order from label 10, and share spare pairs along (10,15),(12,14),(17,19). The base 74 drops to 68. This is the exact price of minimizing the three-error miscorrection modes in the optional full-bank family, not the price of distance five alone.
