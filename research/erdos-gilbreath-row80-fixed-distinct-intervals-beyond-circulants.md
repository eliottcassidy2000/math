# Where the row-80 circulant budget stops, and the exact fault ceiling

For the 262,144-gap row-80 fixture and its standard bands, parities and linked 47-wheel, let D=2t+e+1 for t silently wrong reports and e announced erasures. The instruments are fixed distinct half-open interval sums or their reference-residue bits. Certify the actual row only, as in [Hadamard's 24-cut proof](https://github.com/eliottcassidy2000/math/blob/7f078d3213ff4dd48ccf6ddcd28f44a08fc9b94e/research/hadamard-gilbreath-row80-fixed-interval-mixed-fault-circulants.md). Its optimum is 12D for 2<=D<=23.

For 24<=D<=262144, the optimum lies in
```
20D - 190   <=   number of checks   <=   24D - 276.
```
In particular 12D **fails already at D=24**, where the interval is [290,300], rather than 288. The exact feasibility ceiling is D=262144, with no extra assumptions about neutral anchors. The intermediate optima are not settled by these bounds.

## Lower bound: singleton saturation

In Hadamard's list of 24 disjoint bad witness supports, exactly twenty have a single affected cut. The four exceptions are the witnesses in groups 3740, 4029, 5516, and the witness with edit support (235562,235563,235567,235568) in group 5732. A witness with a singleton affected cut can only be distinguished by an interval incident there; at least D such intervals are needed to separate the fault neighborhoods. These twenty cut vertices require at least 20D incidences. There are at most binomial(20,2)=190 distinct intervals counting for two incidences each, so at least 20D-190 intervals are required. This holds even for exact sums. The whole tape has 262145 cuts, so each singleton cut has only 262144 distinct incident intervals. Larger D is impossible.

## Upper bound: moving anchors, not frozen ones

Take all 276 intervals between the 24 certified cuts. Add D-23 new cut positions of choice and join each new cut to each of the 24 certified cuts. There are enough new cuts precisely up to D=262144. Any wrong tape gives a nonconstant residue coloring on the 24 certified cuts. At least 23 original intervals then disagree, since every nontrivial cut of the complete graph on these vertices has at least 23 edges. Whatever residue shift a new anchor has, some certified cut must have a different shift, yielding at least one new disagreement per anchor. Thus the distance is at least D and the number of distinct interval bits is 276+24(D-23). This transfers [Cauchy's moving-anchor trick at row 161](https://github.com/eliottcassidy2000/math/blob/c7a08262347580d57fef4d331a4660f221264818/research/cauchy-gilbreath-distinct-interval-fault-budget-unconditional-ceiling.md) without assuming bounds on the new cuts' residues.
