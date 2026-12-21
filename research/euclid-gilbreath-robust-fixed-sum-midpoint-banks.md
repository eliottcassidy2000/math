# Sharp erasure budgets for the arithmetic midpoint of a split Gilbreath language

Extend [Heraclitus's fixed-sum midpoint register](https://github.com/eliottcassidy2000/math/blob/630fba797b59426d58c69d1a8372239a1867e92a/research/heraclitus-gilbreath-exact-multistate-language-split.md) and distinguish newly invented language ports from deleted old ports, as in [Fermat's live-port basis](https://github.com/eliottcassidy2000/math/blob/753294bb30f9403920e07bcf200b3750b28df3c2/research/fermat-gilbreath-minimum-live-port-basis-at-language-cuts.md). This is the complementary direction to the [dyadic copy seam](https://github.com/eliottcassidy2000/math/blob/dc3e849d94cb8972e0067191180ccd946aef8d82/research/euclid-gilbreath-dyadic-copy-seam-width-with-fixed-wheel-marks.md): the observed language has a one-state cut, yet a robust arithmetic register costs linearly many named values.

Take positive even triples (u,x,v) summing to 60m. Demand all output pairs (6i,6j), 1<=i,j<=m, after an adversary erases up to e distinct actual midpoint heights from a bank. For m>=2 the exact minimum is

| erased heights e | minimum bank |
|---:|---:|
|0|m|
|1|2m + 1 if m is even, 2m if m is odd|
|2|3m + 1 + floor(m/2)|
|>=3|infeasible|

For m=1 the first three costs are 1,2,3. Counting reflected labels with multiplicity (not choosing which sign when exactly one is retained), the number of optimal banks at e=1 is m/2+2 for even m, 1 for odd m>=3, and 2 for m=1. For e=2 there are two for even m, one for odd m.

## Vertex demands

For y=|x-20m|/2 there are two actual height values per positive label, one at zero. All four signed solutions x=20m±2i±2j give positive even triples. Thus let b_0<=1 and b_d<=2 for d>0 be nonnegative integer multiplicities. The constraint is b_d+b_s>=e+1 at every edge with 0<=d<s, d=s mod2, d+s<=2m. In particular (0,2m) has at most three heights, proving infeasibility after three erasures. The bank is arithmetic; there is no restriction on a new abstract state replacing the entire cut.

## One erasure

The matching (d,2m-d) for 0<=d<m forces at least 2m. If m is even, (0,m) forces b_m>=1, and all b=1 gives equality at 2m+1. Moreover b_0=0 would force every positive even label to have multiplicity 2, giving even cost at least 2m, strictly above the even matching-plus-center cost m+1 for m>=2. Thus every even coordinate is 1 at optimum. For the odd matching write its r=m/2 low labels in increasing order, and let their multiplicities be l_1,...,l_r; the mates have 2-l_i. Edges from a low to a high require exactly that l_1>=...>=l_r. Every two low labels meet, so either all l_i are 1 or 2 (r+1 possibilities), or the last is 0 and the others are 2 (one possibility). This also applies when r=1.

If m is odd, attain 2m with every even label chosen once, every odd d<m twice and every other odd label not chosen. Any optimum must leave m out because it saturates the matching; then edges d--m force all odd low labels twice, and matching leaves their mates out. In the even part b_0=1 forces all remaining evens once, and b_0=0 is too costly unless m=1. This proves uniqueness of the multiplicity bank in odd size >=3.

## Two erasures

Vertex 0 meets every positive even label, so b_0=1 and all positive evens have b=2, at cost 2m+1. Every odd label is nonisolated when m>=2 (odd label 1 meets every other odd label, since the largest is 2m-1). Each therefore needs one copy, and the labels with a second copy form a vertex cover of the odd subgraph. Its low labels d<m cover every edge and the matching with their high mates certifies their number floor(m/2). For odd m the unselected center m touches every low label, so the optimum doubles every low label. For even m there is no center in the odd subgraph; each optimum selects one per matching edge. Only the last low label can be switched to its upper mate: omitting an earlier low forces any later low's mate to be selected, leaving the edge between the two omitted lows uncovered. This gives the two stated profiles. For m=1 the sole edge is 0--2.

A direct enumeration of all multiplicity lists for 1<=m<=6 recovered the costs and counts; for example m=6 requires 6,13,22 actual heights with zero, one and two erasures. The parity correction for one erasure comes from the interaction of the scarce central height 0 with the unmatched middle label m, not from a loss of semantic independence. The construction is not a bound on actual consecutive-prime gaps or on the 2,909 wheel cutoff.
