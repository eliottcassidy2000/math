# Beyond 23 faults-distance units, row 80's distinct-interval budget leaves the 12D law

In the [sharp row-80 fixed-bank theorem](https://github.com/eliottcassidy2000/math/blob/5c47c13a22cf82a701571f85d8fa522eb544c34a/research/euclid-gilbreath-row80-sharp-fixed-interval-noise-law.md), write D=2t+e+1 for t silently wrong replies and e announced erasures. Hold fixed the 262,144 half-gap fixture, its ordinary coarse data, and the full 47-wheel. The theorem gives 12D distinct interval reports for 2≤D≤23. Below, the bounds refer to certifying the true integer row 80, not arbitrary-row identification.

For **24≤D≤262,144**, the optimal distinct fixed count M obeys

    20D − 190 ≤ M ≤ 24D − 276.

In particular at D=24, **290 to 300** checks are required, so the old 12D=288 budget is already impossible. For D>262,144 distinct interval checks cannot suffice at all. No new prime tests or exact raw values are used. The exact high-noise optimum within these bounds is unresolved.

## Lower bound: scarce comparisons between singleton witnesses

Of the 24 disjoint bad witnesses in the cited table, **20 have a single displaced cut**. To tell the true tape from each of those twenty under the prescribed noise, at least D reports must distinguish that witness. A query can tell two of the twenty apart from the true tape only if its endpoints are precisely their two singleton cuts. Because intervals may not be reread, there are at most C(20,2)=190 such double-payments. Every other query contributes at most one to these twenty demands. Thus M+190≥20D. A single cut has only 262,144 distinct incident rank intervals in a tape of that many gaps, proving impossibility above the stated ceiling. These arguments hold even if an interval reports the full exact integer sum.

## Upper bound: arbitrary, not frozen, auxiliary cuts

Start with the complete graph on the 24 verified signed marks of the existing theorem. Every bad tape gives a nonconstant residue coloring of those marks, hence at least 23 disagreements. Add D−23 distinct auxiliary cuts outside the 24 marks, connecting each auxiliary to every marked vertex. Their shifts need not be pinned or even have a prescribed sign. Under a nonconstant coloring of the marked vertices, any auxiliary color differs from at least one marked color. Thus every auxiliary contributes at least one more disagreement, regardless of its own shift. These intervals are all distinct because their endpoints specify the rank interval, and each asks whether its half-gap sum has the actual residue mod 3.

There are 262,145 cut layers in total and 262,121 unmarked layers, enough for D−23 at every feasible D. This uses 276+24(D−23)=24D−276 reports. A bad tape differs in at least D clean reports, so after e erasures and t wrong replies it still differs at least t+1 times; the true tape differs at most t times.

The departure from 12D is caused by running out of distinct comparisons between singleton witness layers, not by a loss of arithmetic information in the residue test.
