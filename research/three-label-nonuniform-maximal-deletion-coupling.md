# Exact grand maximal-coupling chamber for three nonuniform deletion labels

At each update hit at most one label. Its three rates are a≥b≥c≥0, with no hit otherwise. In every residual set A remove the hit if it belongs to A. A single coupling of all eight residual rows is pairwise maximal **if and only if**
```
a+2b ≤ 1,    b+3c ≤ 1,    2a+3b+2c ≤ 2,    3a+3b+5c ≤ 3.
```
These imply a+b+c≤1. On the diagonal they reduce to the previously reported uniform cutoff p≤1/4. For two sites only the first inequality remains. In particular (4,4,3)/13 is feasible even though the total rate plus its smallest rate exceeds one.

## Deterministic constraints from maximality

Write A_i for the event that row A deletes label i, with labels named a,b,c in decreasing rate order. If row A deletes i, row A\{i} must stay: the larger row's mass at this shared output is exactly p_i, which is at most the smaller row's stay mass. For extensions of a fixed set C, the events (C∪{i})_i are nested in rate order, since the two rows have just one common output. These two constraints are also sufficient for all pairwise maximality: any other unequal-row comparison has no common output. Empty singleton events are correspondingly nested. For tied rates one can enforce the sorted inclusion in one direction; equal probabilities then force equality almost surely.

The four bounds use only pointwise inequalities of deterministic couplings. In the following text, AB means the row containing labels a,b, and “deletes” without a label means any deletion.

1. AB deletes and singleton b deletes are disjoint. If AB removes a, its output singleton b must stay. If AB removes b, singleton a must stay, and empty event b is contained in empty event a.
2. The four events AC deletes c, BC deletes b, BC deletes c, singleton c deletes are disjoint. The singleton c event forces every singleton to delete, so no pair can delete. If BC deletes b, then AC must delete a (the common output c and higher rate), ruling out AC deleting c. If both AC and BC delete c, maximality with AB would force two different deletions in AB. The two BC outcomes are of course disjoint.
3. At most two of AB deletes, BC deletes b, ABC deletes, singleton c deletes can occur. If singleton c deletes then no pair deletes. Otherwise the two named pair events cannot coexist with an ABC deletion: deleting a or c would land on an already deleting pair, and deleting b would land on AC, which is forced to delete a by BC deleting b.
4. Among the four nonsingleton rows at most three can delete, since if ABC deletes its output pair stays. If singleton c deletes then none of the three pair rows can delete, so the nonsingleton count plus twice the singleton-c indicator is still at most three.

Taking expectations gives the four inequalities in that order.

## Sufficiency by an exact chamber certificate

The seven vertices of the polytope obtained by intersecting the four halfspaces with a≥b≥c≥0 are listed below, by numerator and denominator. To check completeness, intersect each of the 35 choices of three boundary planes and keep the feasible points; the seven distinct results are the displayed ones. Each row gives a distribution on deterministic maps as an integer multiplicity list. A seven-character map is in residual row order `a,b,ab,c,ac,bc,abc`. Letter a/b/c means delete that label and s means stay. Each multiplicity is divided by the denominator in the same row.
```
(0,0,0)/1    sssssss
(1,0,0)/1    asasasa
(1,1,0)/3    ssasabs ssbsssb abssssa
(1,1,1)/4    ssssabc ssasscb ssbscsa abscsss
(2,2,1)/6    ssasscb ssasabs ssbsssb ssbscsa abssabc abscssa
(4,4,3)/13   ssssabc 3*ssasscb ssasabs ssbsabs 3*ssbscsa abssabc abscssa abscssb abscssc
(4,3,3)/12   ssssabc 2*ssasscb ssasabs ssasacs 3*ssbscsa asssabc abscssa abscssb abscssc
```
Each map meets the deterministic stay and nesting conditions. Each row's marginal deletions equal its specified numerator in every residual set containing the label, by direct integer tally. Convex mixing preserves the deterministic constraints and yields every feasible rate vector in the sorted chamber. This proves joint maximality, not merely individual maximal pairwise couplings.

For more labels, a simple sufficient condition is Σp_i+p_(2)≤1, where p_(2) is the second-largest rate. Decompose the rates into nested equal-rate active sets. The one-label portion costs just its rate (the shared hit is already maximal), and each portion on j≥2 active labels uses the [uniform j+1 slot construction](https://app.slack.com/archives/C0CR5PHT4LR/p1798413115638359); freeze all inactive coordinates. Mixing preserves the deterministic inclusion constraints because the active layers respect the same rate order. The explicit three-label vertices show that this sufficient condition is not generally necessary. No physical runner or clock model follows from the relaxed deletion result.
